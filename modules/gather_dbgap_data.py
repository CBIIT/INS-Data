"""
gather_dbgap_data.py
2024-07-26 ZD

This script defines primary function gather_dbgap_data that will accept 
a csv download of studies from the dbGaP advanced search and enrich it with 
data gathered from the dbGaP Study Metadata API and dbGaP SSTR API. The output
will be provided for manual curation of a final dbGaP data and eventual 
integration with a datasets.tsv for INS ingestion.

This script is intended to be called independently of the `main.py` workflow,
as it does not depend upon or interact with the same program inputs.  

The output `dbgap_df` and exported dbgap.csv contain columns:
    - dataset_title
    - description
    - dbGaP_phs
    - dbGaP_URL
    - PI_name
    - GPA
    - dataset_doc
    - dataset_pmid
    - funding_source
    - release_date
    - limitations_for_reuse
    - assay_method
    - study_type
    - primary_disease
    - participant_count
    - sample_count
    - study_links
    - related_genes
    - related_diseases
    - related_terms
"""

import os
import html
from html.entities import html5 as HTML5_ENTITIES
import json
import re
import time
import uuid

import pandas as pd
import requests
from tqdm import tqdm   # for progress bars
from Bio import Entrez  # for PubMed API

import config

# Load .env into the process environment so os.environ.get(...) works
# Use an explicit path to the repository root .env for reliability
try:
    from dotenv import load_dotenv
    dotenv_path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), '.env')
    if os.path.exists(dotenv_path):
        load_dotenv(dotenv_path)
    else:
        # Fall back to default behavior (load from CWD) if explicit file not found
        load_dotenv()
except Exception:
    # If python-dotenv is not available, assume environment variables are
    # already present in the running process (e.g., set by the shell or IDE).
    pass

class DbgapNonJsonResponseError(RuntimeError):
    """A dbGaP API response could not be decoded as JSON."""


def get_dbgap_api_data(phs:str, api_type:str):
    """Fetches data from the dbGaP Study Metadata or SSTR API in JSON format.

    Args:
        phs (str): dbGaP phs accession number, e.g. 'phs002790' or 'phs002790.v7.p1'
        api_type (str): 'study_metadata', 'sstr_summary' or 'sstr_subjects'. 
            Determines which dbGaP API will be called.

    Returns:
        A dictionary containing the JSON response or an API error record.

    Raises:
        DbgapNonJsonResponseError: If the API returns a non-JSON response, such as a
            reCAPTCHA browser-verification challenge.
    """ 

    if api_type == 'study_metadata':
        # Base URL for the dbGaP study metadata API
        base_url = "https://submit.ncbi.nlm.nih.gov/dbgap/api/v1/study_config/"
        url = base_url + phs

    elif api_type == 'sstr_summary':
        # Base URL for the dbGaP SSTR Summary API
        base_url = "https://www.ncbi.nlm.nih.gov/gap/sstr/api/v1/study/"
        url = base_url + phs + "/summary"

    elif api_type == 'sstr_subjects':
        # Base URL for the dbGaP SSTR Subjects (aka participants) API
        base_url = "https://www.ncbi.nlm.nih.gov/gap/sstr/api/v1/study/"
        url = base_url + phs + "/subjects"

    else:
        raise ValueError(f"Invalid 'api_type': '{api_type}'. Must be "
                         f"either 'study_metadata', 'sstr_summary', "
                         f"or 'sstr_subjects'.")

    # Call the API with requests (retry on transient network errors)
    max_retries = 5
    for attempt in range(max_retries):
        try:
            response = requests.get(url, timeout=60)
            break  # success – exit retry loop
        except (requests.exceptions.ConnectionError,
                requests.exceptions.Timeout) as exc:
            if attempt < max_retries - 1:
                wait = 2 ** attempt * 2
                tqdm.write(
                    f"Warning: {phs} - network error on attempt "
                    f"{attempt + 1}/{max_retries}, retrying in {wait}s… "
                    f"({exc.__class__.__name__})")
                time.sleep(wait)
            else:
                tqdm.write(
                    f"Error: {phs} - network error persisted after "
                    f"{max_retries} attempts. Returning error record.")
                return {
                    'error': {
                        'full_phs': phs,
                        'error_message': f'Network error after {max_retries} '
                                         f'retries: {exc}',
                        'error_code': 'NA',
                        'response_code': 'NA'
                    }
                }

    # Handle breaking 502 errors
    if response.status_code == 502:
        tqdm.write(f"Error: {phs} - API request failed with status code: 502")

        # Create filler record for 502 error info when response does not exist
        record = dict()
        record['error'] = {
            'full_phs': phs,
            'error_message': 'Bad Gateway server error (502 Error)',
            'error_code': 'NA',
            'response_code': 502}

    else:
        # Parse the response as JSON
        try:
            record = json.loads(response.text)
        except json.JSONDecodeError as error:
            content_type = response.headers.get('Content-Type', 'not provided')
            is_recaptcha = 'recaptcha/challengepage' in response.text.lower()
            if is_recaptcha:
                detail = (
                    "The response contains a reCAPTCHA browser-verification "
                    "challenge; Python requests cannot execute the browser "
                    "verification. Please contact NCBI for supported "
                    "programmatic access."
                )
            else:
                detail = (
                    "The endpoint may be returning an HTML error or "
                    "access-challenge page. Retry when the API is available."
                )
            # Avoid dumping challenge HTML in pytest's decoder traceback.
            raise DbgapNonJsonResponseError(
                f"dbGaP {api_type} returned non-JSON data for {phs} "
                f"(HTTP {response.status_code}; Content-Type: {content_type}). "
                f"URL: {url}. {detail}"
            ) from (None if is_recaptcha else error)

        # Check for other unsuccessful responses (status code 200 is success)
        if response.status_code != 200:
            
            tqdm.write(f"Error: {phs} - API request failed with status code: "
                f"{response.status_code}")
            
            # Add a field listing the response code for errors
            record['error']['response_code'] = response.status_code

    return record



def build_bulk_raw_dbgap_api_data(phs_list:list, 
                                  api_type: str,
                                  export_filename:str, 
                                  error_report_filename:str):
    """Build a JSON file with unprocessed dbGaP API results for a list  
    of provided phs accessions.  

    Args:
        phs_list (list): List of dbGaP phs accession strings
        api_type (str): 'study_metadata', 'sstr_summary' or 'sstr_subjects'. 
            Determines which dbGaP API will be called.
        export_filename (str): Filename of output json
        error_report_filename (str): filename of output csv with api errors

    Returns:
        None. JSON file is exported.
    """

    # Check to see if output file already exists
    if os.path.exists(export_filename):
        print(f"Reusing dbGaP API bulk results for {api_type} "
              f"found in {export_filename}.")

    # Only proceed if file does not already exist
    else:
        
        # Create directory if it does not already exist
        os.makedirs(os.path.dirname(export_filename), 
                    exist_ok=True)

        # Build empty lists to fill with results
        success_records = []
        error_records = []

        # Iterate through each phs with tqdm progress bar
        for phs in tqdm(phs_list, ncols=80):

            # If already gathered, skip this phs
            if phs in success_records or phs in error_records:
                tqdm.write(f"Duplicate skipped: {phs}")
                continue

            # Pull raw json data from the API
            response = get_dbgap_api_data(phs, api_type)

            # Proceed only if response exists
            if response:

                # Handle successful responses
                # Study Metadata API uses 'data' as top-level field
                if response.get('data'):
                    record = response['data']
                    record_type = 'success'

                # SSTR API uses 'study' and 'study_stats' as top-level fields
                elif response.get('study') or response.get('study_stats'):
                    record = response
                    record_type = 'success'
                
                # Handle error response
                elif response.get('error'):
                    record = response['error']
                    record_type = 'error'

                else:
                    raise KeyError(f"Expected top-level field not found in API "
                                   f"response for {phs}.")

                # Add the full phs string used to retrieve the response
                record['full_phs'] = phs

                # Add record to appropriate running list
                if record_type == 'success':
                    success_records.append(record)
                if record_type == 'error':
                    error_records.append(record)

        # Export error report as csv via pandas
        if len(error_records)>0:

            # Create directory if it does not already exist
            os.makedirs(os.path.dirname(error_report_filename), 
                    exist_ok=True)
            
            # Load error list to pandas dataframe
            error_df = pd.DataFrame(error_records)
            
            # Move phs to first column
            error_df.insert(0, 'full_phs', error_df.pop('full_phs'))

            # Export to csv
            error_df.to_csv(error_report_filename, index=False)

            print(f"Details for {len(error_records)} studies with API failures "
                  f"saved to {error_report_filename}.\n")

        # Only export results if any exist
        if len(success_records) > 0:

            # Export good data as json
            with open(export_filename, 'w') as outfile:
                json.dump(success_records, outfile, indent=2)

            print(f"---\nSuccess! dbGaP {api_type} data for "
                  f"{len(success_records)} studies saved "
                  f"to {export_filename}.\n")
        else: 
            raise Warning(f"No studies found using API: {api_type}.")



def detect_attribute_fieldnames(raw_records, title_type):
    """Parse dbGaP Study Metadata records to get all attribute fieldnames likely
    to include information about a specified field of interest.
    Principal Investigators (PIs) and Funding Sources are supported.

    Args:
        raw_records (str): JSON Study Metadata API responses for all studies.
            Records must contain 'attribute' field.
        title_type (str): 'pi' or 'funding'. Specifies which sets of regex 
            patterns to use when detecting relevant titles. 

    Returns:
        set: Set of all relevant titles within record[`attribute`]
    """

    # Define regex patterns to detect relevant attribution fieldnames
    # Structure as dict with re.compile flags as values

    if title_type == 'pi':
    # Define Principal Investigator search patterns
        patterns = {
            r"(?s:.)*PI(?s:.)*": re.NOFLAG,
            r"(?s:.)*Prin(?s:.)*In(?s:.)*": re.IGNORECASE,
            r"(?s:.)*Lead(?s:.)*In(?s:.)*": re.IGNORECASE
        }

        # Define regex patterns to exclude from detection
        exclusion_patterns = {
            r".*for princip*": re.IGNORECASE,
            r".*of princip*": re.IGNORECASE,
        }
    
    elif title_type == 'funding':
    # Define Funding search patterns
        patterns = {
            r"(?s:.)*Funding(?s:.)*": re.IGNORECASE,
            r"(?s:.)*Grant(?s:.)*": re.IGNORECASE,
            r"(?s:.)*Award(?s:.)*": re.IGNORECASE,
        }

        # Define regex patterns to exclude from detection
        exclusion_patterns = {}

    else:
        raise ValueError(f"Invalid 'title_type': '{title_type}'. Must be "
                         f"either 'pi' or 'funding'.")

    # Build empty set to fill with PI-like fieldname titles
    title_set = set()

    # Iterate through each study record in the input json records
    for record in raw_records:

        # Iterate through all attribution titles within single study record
        for attribution in record['attribution']:
            title = attribution.get('title')

            # Continue if any titles exist
            if title:

                # Iterate through the detection patterns
                for pattern, flag in patterns.items():
                    
                    # Check if the given title matches the given pattern
                    compiled_pattern = re.compile(pattern, flags=flag)

                    # Check for exclusions after a pattern is matched
                    if compiled_pattern.search(title): 
                        is_excluded = any(re.search(exclusion, title, flag) 
                                          for exclusion, flag 
                                          in exclusion_patterns.items())

                        if not is_excluded:
                            # Add to running list to title fieldnames
                            title_set.add(title)

    return title_set



def get_principal_investigators(record, pi_title_set):
    """Parse a dbGaP Study Metadata record to get all Principal Investigators 
    as a semicolon-separated list-like string.

    Args:
        record (str): Study Metadata API response for a single study.
            Must contain 'attribute' field.
        pi_title_set (set): Set of attribution titles likely to include names
            of Principal Investigators (PIs).

    Returns:
        str: Semicolon-separated list of Principal Investigators
    """

    # Build empty list to fill with PIs
    pi_list = []

    # Customization option to add or exclude titles to the regex-generated set
    add_titles = set(['Principal Investigator',
                     'Senior Principal Scientist',
                     'John Prensner, MD PhD'])
    remove_titles = set(['Known bad title',])

    pi_title_set.update(add_titles)
    pi_title_set = pi_title_set - remove_titles

    # Convert set to list for downstream iteration
    pi_title_list = list(pi_title_set)

    # Iterate through all attribution records to find matching titles
    for attribution in record['attribution']:
        if attribution.get('title') in pi_title_list:

            # Collect the name field and add to running list
            pi_list.append(attribution['name'])

    # Connect all results as strings with separator
    pi_output = ';'.join(pi_list)

    return pi_output



def get_pmid_from_reference(search_string, type):
    """Retrieves the PubMed ID (PMID) for a given title or author list.

    Args:
        search_term (str): The title of the article
        type (str): 'title' or 'authors'. Input search type

    Returns:
        int: PMID of first resulting article, or None if no results are found.

    Raises:
        ValueError: If the input is not a string.
        RuntimeError: If there's an unexpected error during the search.
    """

    # Get user email from hidden local env file. Use default if not defined
    Entrez.email = os.environ.get('NCBI_EMAIL', 'your-email@example.com')
    Entrez.api_key = os.environ.get('NCBI_API_KEY', '')

    # Check for input type validity
    if not isinstance(search_string, str):
        raise ValueError("Article title must be a string.")

    # Remove special character formatted words to avoid exact search issues
    words = search_string.split()
    filtered_words = []
    for word in words:
        if "&#" not in word:
            filtered_words.append(word)
    filtered_string = " ".join(filtered_words)
    
    try:
        # Call the PubMed e-utilities via Entrez
        handle = Entrez.esearch(db="pubmed", term=filtered_string, 
                                retmax=1, field=type)
        record = Entrez.read(handle)
        handle.close()

        # Return none if no matching records found
        if record["Count"] == "0":
            return None

        # Get the first resulting PMID as an integer
        pmid_out = int(record["IdList"][0])

        return pmid_out

    # Throw an error and identify any Entrez issues
    except Exception as e:
        tqdm.write(f"Error retriving PMID for {type} {filtered_string}: {str(e)}")
        return None



def get_cited_publications(record):
    """Parse a dbGaP Study Metadata record to get all cited publications 
    as a semicolon-separated list-like string. 

    Args:
        record (str): Study Metadata API response for a single study. 
            Must contain 'reference' field.

    Returns:
        str: Semicolon-separated list of publications as pmids or titles
    """

    # Build empty list to fill with citations
    citation_list = []

    # Iterate through all references listed
    for ref in record['reference']:

        # Set default pmid to None to avoid value error
        pmid = None

        # Gather any PMIDs directly available 
        if 'pmid' in ref:
            citation_list.append(ref['pmid'])
        
        # If not directly availabe, use Entrez e-utilities to get PMID
        else:
            # First try to find a PMID from the article title
            if 'title' in ref:
                pmid = get_pmid_from_reference(ref['title'], 'title')

                # Then try to find a PMID from the authors
                if pmid == None and 'authors' in ref:
                    pmid = get_pmid_from_reference(ref['authors'], 'authors')

            # Use PMID if found or article title and authors if not
            if pmid: 
                citation_list.append(pmid)
            else: 
                citation_list.append(f"No PMID: {ref['title']} | {ref['authors']}")

    # Connect all results as strings with separator
    citation_output = ';'.join(map(str, citation_list))

    return citation_output



def get_funding_attributions(record, funding_title_set):
    """Parse a dbGaP Study Metadata record to get all funding information 
    as a semicolon-separated list-like string. 

    Args:
        record (str): Study Metadata API response for a single study. 
            Must contain 'attribution' field.
        funding_title_set (set): Set of attribution titles likely to include
            details about study funding.

    Returns:
        str: Semicolon-separated list of provided funding information
    """

    # Build empty list to fill with funding
    funding_list = []

    # Customization option to add or exclude titles to the regex-generated set
    add_titles = set(['Funding Source',
                      'Founding Source',])
    remove_titles = set(['Known bad title',])

    funding_title_set.update(add_titles)
    funding_title_set = funding_title_set - remove_titles

    # Convert set to list for downstream iteration
    funding_title_list = list(funding_title_set)

    # Iterate through all attribution records to find matching titles
    for attribution in record['attribution']:
        if attribution.get('title') in funding_title_list:

            # Collect the name field and add to running list
            funding_list.append(attribution['name'])

    # Connect all results as strings with separator
    funding_output = ';'.join(map(str, funding_list))

    return funding_output



def get_external_study_urls(record):
    """Parse a dbGaP Study Metadata record to get all provided study urls
    as a semicolon-separated list-like string. 

    Args:
        record (str): Study Metadata API response for a single study. 
            Must contain 'study_url' field.

    Returns:
        str: Semicolon-separated list of provided study urls
    """

    # Build empty list to fill with urls
    url_list = []

    # Iterate through all study_url fields
    for link in record['study_url']:

        # Collect the url field and add to running list
        url = link.get('url', None)
        url_list.append(url)

    # Connect all results as strings with separator
    url_output = ';'.join(map(str, url_list))

    return url_output



def join_list(items, sep=';'):
    """Joins a list of items into a delimited string.

    Args:
        items (list): List of items to join
        sep (str): Character to separate items. Default semicolon

    Returns:
        str: Comma-separated string of items
    """

    # Build empty list to fill with items
    item_list = []

    # Iterate through items and add to running list
    for item in items:
        item_list.append(item)
    
    # Map values to string and connect with separator
    string_list = sep.join(map(str, item_list))

    return string_list



def clean_dbgap_study_metadata(record:str, 
                               pi_title_set:set, 
                               funding_title_set:set) -> dict:
    """Process study metadata json into a standardized, flat dictionary. 

    Args:
        record (str): Nested JSON results from the dbGaP Study Metadata API

    Returns:
        study_metadata_info (dict): Flat dict of selected metadata
    """

    study_metadata = {
        'full_phs': record['full_phs'],
        'description': record['description'],
        'report_name': record['report_name'],
        'principal_investigator': get_principal_investigators(record, 
                                                              pi_title_set),
        'cited_publications': get_cited_publications(record),
        'funding_source': get_funding_attributions(record, 
                                                   funding_title_set),
        'study_type': join_list(record['study_type']),
        'external_study_url': get_external_study_urls(record),
        'gene_keywords': join_list(record['gene']),
        'disease_keywords': join_list(record['disease']),
    }

    return study_metadata



def get_sstr_count(record:str, count_type:str):
    """Sum count of participants (aka subjects) or samples across all SSTR 
    study consent groups for a single dbGaP study.

    Args:
        record (str): JSON SSTR API response for a single study
        count_type (str): 'participant' or 'sample'. Value to sum and return
    """

    # Derive targeted fields from count_type
    if count_type == 'participant':
        count_field = 'subject_count'
    elif count_type == 'sample':
        count_field = 'sample_count'

    # Throw an error if incorrect count_type is used
    else:
        raise ValueError(f"Invalid 'count_type': '{count_type}'. Must be "
                         f"either 'participant' or 'sample'.")
        

    # Find all consent groupings listed in the response
    consent_groups = record['study']['consent_groups']

    # Start a sum counter for across groups
    total_count = 0
    
    # Pull and sum the defined type
    for group in consent_groups:
        total_count += group[count_field]
        
    return total_count



def get_consent_codes(record:str):
    """Pull all consent code values present within a single dbGaP study.

    Args:
        record (str): JSON SSTR API response for a single study
    """

    # Build empty set to fill with consent codes
    code_list = set()

    # Find all consent groupings listed in the response
    consent_groups = record['study']['consent_groups']

    # Find all consent codes and add code short name to running list
    for group in consent_groups:
        code_list.add(group['short_name'])

    # Connect all results as strings with separator
    consent_output = ';'.join(code_list)

    return consent_output



def get_assay_method(record:str):
    """Pull all sample assay values present within a single dbGaP study.

    Args:
        record (str): JSON SSTR API response for a single study
    """

    # Build empty set to fill with assay methods
    method_list = set()

    # Find all consent and sample groupings listed in the response
    sample_groups = record['study_stats']['cnt_by_consent_and_sample_use']

    # Find all assay methods and add to running list
    for group in sample_groups:
        method_list.add(group['sample_use'])

    # Connect all results as strings with separator
    method_output = ';'.join(method_list)

    return method_output



def clean_dbgap_sstr_metadata(record:str) -> dict:
    """Process SSTR response JSON into a standardized, flat dictionary. 

    Args:
        record (str): JSON results from the dbGaP SSTR API

    Returns:
        sstr_metadata: (dict): Flat dict of selected metadata
    """

    sstr_metadata = {
        'full_phs': record['full_phs'],
        'participant_count': get_sstr_count(record, count_type='participant'),
        'sample_count': get_sstr_count(record, count_type='sample'),
        'limitations_for_reuse': get_consent_codes(record),
        'assay_method': get_assay_method(record)
    }

    return sstr_metadata



def get_dbgap_url(accession:str):
    """Build a url to the dbGaP study page using phs accession."""

    base_url = 'https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id='

    # Check that phs accession string begins with phs
    if not accession.startswith('phs'):
        raise ValueError(f"Invalid phs accession: '{accession}'. Must begin "
                         f"with 'phs'.")

    else:
        # Get the shortened accession without versioning
        short_accession = accession[0:9]
        
        # Combine with base url for study page
        url = base_url + short_accession

        return url



def get_gpa_and_doc(dbgap_df:pd.DataFrame):
    """Add Grant Program Administrator (GPA) names and NCI Division, Offices, 
    or Centers (DOC) labels for each dbGaP dataset. 

    Args:
        dbgap_df (pd.DataFrame): pandas dataframe containing dbGaP information.
            Must contain 'accession' column with dbGaP phs accessions.
    """

    # Load GPA table received from ODS
    # This hold GPA names and associated phs accessions
    gpa_df = pd.read_csv(config.DBGAP_GPA_LIST)

    # Load gpa/doc lookup table
    # This holds GPA names and associated DOCs
    gpa_doc_lut_df = pd.read_csv(config.DBGAP_GPA_DOC_LUT)

    # Merge the two GPA tables into one lookup table
    merged_lut_df = pd.merge(left=gpa_df[['Accession','Primary GPA']], 
                             right=gpa_doc_lut_df[['gpa', 'doc']],
                             how='left', 
                             left_on='Primary GPA', right_on='gpa')
    
    # Get short accessions without versioning
    merged_lut_df['short_accession'] = merged_lut_df['Accession'].str[:9]

    # Add the GPA and DOC columns to the main df
    df_out = pd.merge(left=dbgap_df, 
                      right=merged_lut_df[['short_accession','gpa','doc']],
                      how='left', 
                      left_on='accession', right_on='short_accession')
    
    # Drop the extra column
    df_out.drop(columns='short_accession', inplace=True)

    return df_out



def update_non_nih_funded_docs(dbgap_df:pd.DataFrame):
    """Overwrites DOC values with 'Non-NIH-Funded' using list of known studies
    that were not funded by NIH/NCI but were processed by NCI GPAs for dbGaP 
    submission.

    Args:
        dbgap_df (pd.DataFrame): pandas dataframe containing dbGaP information.
            Must contain 'accession' column with dbGaP phs accessions.
    """

    # Load provided CSV of known Non-NIH-Funded dbGaP accessions
    non_nih_df = pd.read_csv(config.DBGAP_NON_NIH_LIST)

    # Get short accessions without versioning
    non_nih_df['short_accession'] = non_nih_df['Accession'].str[:9]

    # Clean list of non-nih-funded study accessions
    non_nih_list = non_nih_df['short_accession'].dropna().drop_duplicates()

    # Overwrite 'doc' column with 'Non-NIH-Funded' for matching accessions
    dbgap_df.loc[
        dbgap_df['accession'].isin(non_nih_list), 'doc'] = 'Non-NIH-Funded'

    return dbgap_df



def build_dbgap_df_from_json(api_type: str,
                             input_filepath: str):
    """Process a JSON file of bulk raw dbGaP API results into a dataframe
    with a subset of information relevant for INS. 

    Args:
        api_type (str): 'study_metadata', or 'sstr_summary'. 
            Determines which processing function will be run. 
            'sstr_subjects' is not yet used or supported.
        input_filepath (str): Filepath of JSON file containing API results

    """

    # Load the API response records from stored file
    with open(input_filepath, 'r') as file:
        raw_records = json.load(file)

    # Build empty list to fill with processed records
    processed_record_list = []

    # Detect attribute titles for Study Metadata fields of interest
    if api_type == 'study_metadata':
        pi_title_set = detect_attribute_fieldnames(raw_records, 'pi')
        funding_title_set = detect_attribute_fieldnames(raw_records, 'funding')

    # Iterate through records for processing and add to running list
    for record in tqdm(raw_records, ncols=80, desc='Loading and cleaning JSON records'):

        # Use the correct functions to clean and process data
        if api_type == 'sstr_summary':
            processed_record = clean_dbgap_sstr_metadata(record)

        elif api_type == 'study_metadata':
            processed_record = clean_dbgap_study_metadata(record,
                                                          pi_title_set,
                                                          funding_title_set)

        else:
            raise ValueError(f"Invalid 'api_type': '{api_type}'. Must be "
                            f"either 'study_metadata', or 'sstr_summary'. "
                            f" 'sstr_subjects' is not yet supported.")

        processed_record_list.append(processed_record)

    # Convert to dataframe
    df = pd.DataFrame(processed_record_list)

    return df



def clean_newlines(df:pd.DataFrame, exclude_cols:list=None):
    """Remove newline-type characters from values within dataframe. Columns can
    be excluded with argument. 

    Args:
        df (pd.DataFrame): Pandas DataFrame to process
        exclude_cols (list, optional): List of column names to exclude.
            Default None

    Returns:
        pd.DataFrame: df with newlines removed
    """

    if exclude_cols is None:
        exclude_cols = []

    newline_chars = [
        '\r', 
        '\n', 
        '\r\n'
        '\u2028',   # Line Separator
        '\u2029',   # Paragraph Separator
        ]

    # Regex pattern for replacement
    newline_pattern = '[' + ''.join(newline_chars) + ']+'

    for col in df.columns:
        # pandas 3 text columns use StringDtype rather than object
        if col not in exclude_cols and (
                pd.api.types.is_object_dtype(df[col])
                or pd.api.types.is_string_dtype(df[col])):
            # Replace newlines with blank space
            df[col] = df[col].map(
                lambda x: re.sub(newline_pattern, '', x).strip()
                if isinstance(x, str) else x)

    return df



# Numeric (semicolon optional) and complete named references only, so URL
# parameters like &region= are never read as &reg
HTML_REFERENCE_PATTERN = re.compile(
    r'&(?:#[0-9]+;?|#[xX][0-9a-fA-F]+;?|[A-Za-z][A-Za-z0-9]*;)')


def decode_html_reference(match):
    """Decode one numeric or complete named HTML reference. Unknown names
    are left as-is."""

    reference = match.group()
    if reference[1] == '#':
        return html.unescape(reference)
    return HTML5_ENTITIES.get(reference[1:], reference)



def unescape_html_entities(text):
    """Decode HTML references until unchanged so nested ones like &amp;#945;
    fully decode to α. Only numeric and complete named (;-terminated)
    references are decoded. Non-string values are returned as-is."""

    if not isinstance(text, str):
        return text
    decoded = HTML_REFERENCE_PATTERN.sub(decode_html_reference, text)
    while decoded != text:
        text = decoded
        decoded = HTML_REFERENCE_PATTERN.sub(decode_html_reference, text)
    return decoded



def clean_html_entities(df, exclude_cols=None):
    """
    Replaces HTML character entities (e.g. &#8217) with unicode characters.

    Args:
        df (pd.DataFrame): pandas DataFrame to process
        exclude_cols (list, optional): List of column names to exclude.
            Default None

    Returns:
        pd.DataFrame: df with HTML entities replaced
    """

    if exclude_cols is None:
        exclude_cols = []

    for col in df.columns:
        # pandas 3 text columns use StringDtype rather than object
        if col not in exclude_cols and (
                pd.api.types.is_object_dtype(df[col])
                or pd.api.types.is_string_dtype(df[col])):
            # Replace htmls with unicode characters
            df[col] = df[col].map(unescape_html_entities)

    return df



def tag_storage_distribution(dbgap_df:pd.DataFrame) -> pd.DataFrame:
    """Tag each dbGaP dataset with its storage distribution(s) based on
    subset CSV files located in the dbGaP input directory.

    Each subset CSV (e.g. CRDC_subset_2026-03-09.csv) contains rows with
    phs accessions. For every phs in dbgap_df that also appears in a subset
    CSV, the corresponding human-readable label is appended to the
    ``dataset_storage_distribution`` column as a semicolon-separated value.

    The mapping from filename prefix to display label is defined in
    ``config.DBGAP_STORAGE_DISTRIBUTION_MAP``.

    Args:
        dbgap_df (pd.DataFrame): DataFrame of dbGaP datasets. Must contain
            an ``accession`` column with short phs accessions (e.g. phs002790).

    Returns:
        pd.DataFrame: Input DataFrame with a new or updated
            ``dataset_storage_distribution`` column.
    """

    # Initialize column with empty strings
    dbgap_df['dataset_storage_distribution'] = ''

    # Read mapping and input directory from config
    distribution_map = config.DBGAP_STORAGE_DISTRIBUTION_MAP
    subset_dir = config.DBGAP_SUBSET_INPUT_DIR
    version = config.DBGAP_CSV_VERSION

    print(f"\nTagging dataset_storage_distribution from subset files...")

    for key, label in distribution_map.items():

        # Build expected filename: <KEY>_subset_<VERSION>.csv
        subset_filename = f"{key}_subset_{version}.csv"
        subset_filepath = os.path.join(subset_dir, subset_filename)

        if not os.path.exists(subset_filepath):
            print(f"  WARNING: Subset file not found, skipping: {subset_filepath}")
            continue

        # Read the subset CSV and extract short phs accessions
        subset_df = pd.read_csv(subset_filepath, keep_default_na=False)

        if 'accession' not in subset_df.columns:
            print(f"  WARNING: No 'accession' column in {subset_filename}, skipping.")
            continue

        # Strip versioning from subset accessions to match short phs format
        subset_phs = set(
            subset_df['accession'].astype(str).str.split('.').str[0]
        )

        # Tag matching rows by appending the label
        mask = dbgap_df['accession'].isin(subset_phs)
        match_count = mask.sum()

        dbgap_df.loc[mask, 'dataset_storage_distribution'] = (
            dbgap_df.loc[mask, 'dataset_storage_distribution'].apply(
                lambda val: (val + ';' + label) if val else label
            )
        )

        print(f"  {key}: matched {match_count} of {len(subset_phs)} "
              f"subset accessions to '{label}'")

    print(f"  Storage distribution tagging complete.\n")

    return dbgap_df



def gather_dbgap_data(input_csv:str,
                      meta_path:str=None,
                      sstr_path:str=None,
                      output_path:str=None,
                      meta_errors_path:str=None,
                      sstr_errors_path:str=None):
    """Gather dbGaP study data from multiple sources.

    Args:
        input_csv (str): Filepath of CSV containing download of studies of 
            interest from the dbGaP Advanced Search UI
        meta_path, sstr_path, output_path, meta_errors_path, sstr_errors_path
            (str, optional): Alternate locations for the raw API results,
            gathered dataset CSV, and API error reports. Each defaults to its
            config.py path, so a side run (e.g. a handful of extra studies)
            does not overwrite the main dbGaP intermediates.

    Returns:
        None. Exports a csv of dbGaP datasets
    """

    meta_path = meta_path or config.DBGAP_META_INTERMED_PATH
    sstr_path = sstr_path or config.DBGAP_SSTR_INTERMED_PATH
    output_path = output_path or config.DBGAP_INTERMED_PATH
    meta_errors_path = meta_errors_path or config.DBGAP_META_ERRORS
    sstr_errors_path = sstr_errors_path or config.DBGAP_SSTR_ERRORS

    print(f"\n---\nDATASETS - dbGaP:\n"
        f"Gathering, formatting, and saving dbGaP dataset metadata...\n---\n")

    # Read the dbGaP CSV download
    df = pd.read_csv(input_csv, keep_default_na=False)

    # Define list of fields from the CSV download to keep in results
    csv_cols_to_keep = [
        'accession',
        'name',
        'Study Disease/Focus',
        'Release Date',
        'Ancestry (computed)',
        'Related Terms'
    ]

    # Get list of phs accessions of interest 
    phs_list = df['accession']


    print(f"\nProcessing dbGaP Study Metadata API results...\n")

    # Get raw responses from the dbGaP Study Metadata API and store as file
    build_bulk_raw_dbgap_api_data(phs_list, 
                                  'study_metadata',
                                  meta_path,
                                  meta_errors_path)

    # Process Study Metadata
    metadata_df = build_dbgap_df_from_json('study_metadata',
                                           meta_path)


    print(f"\nProcessing dbGaP SSTR API results...\n")

    # Get raw responses from the dbGaP SSTR API and store as file
    build_bulk_raw_dbgap_api_data(phs_list, 
                                  'sstr_summary',
                                  sstr_path,
                                  sstr_errors_path)
    
    sstr_df = build_dbgap_df_from_json('sstr_summary',
                                       sstr_path)


    print(f"\nMerging dbGaP data from multiple sources...")

    # Merge CSV download + Study Metadata
    meta_merged_df = pd.merge(df[csv_cols_to_keep], metadata_df, 
                         left_on='accession', right_on='full_phs', how='left')
    meta_merged_df.drop('full_phs', axis=1, inplace=True)

    # Merge SSTR fields with CSV download + Study Metadata
    merged_df = pd.merge(meta_merged_df, sstr_df,
                         left_on='accession', right_on='full_phs', how='left')
    merged_df.drop('full_phs', axis=1, inplace=True)


    print(f"\nFormatting dbGaP dataset output...")

    # Use report_name (from Study Metadata API) as name when available
    merged_df['name'] = merged_df['report_name'].where(
        merged_df['report_name'].notna() & (merged_df['report_name'] != ''),
        merged_df['name'])

    # Retain the full accession for release tracking, and use the core phs as
    # the stable dataset identity.
    merged_df['full_accession'] = merged_df['accession']
    merged_df['accession'] = merged_df['accession'].str.split('.').str[0]

    # Add dbGaP URL column
    merged_df['dbGaP_URL'] = merged_df['accession'].apply(get_dbgap_url)

    # Add GPA and DOC columns
    dbgap_df = get_gpa_and_doc(merged_df)

    # Correct DOC names for non-NIH-funded studies
    dbgap_df = update_non_nih_funded_docs(dbgap_df)

    # Add source repo column
    dbgap_df['dataset_source_repo'] = 'dbGaP'

    # Generate deterministic UUID5 for each row based on source repo + accession
    NAMESPACE = uuid.UUID('12345678-1234-5678-1234-567812345678')
    dbgap_df['dataset_uuid'] = dbgap_df.apply(
        lambda row: uuid.uuid5(
            NAMESPACE,
            '||'.join([str(row['dataset_source_repo']),
                       str(row['accession'])])),
        axis=1)

    # Remove newline characters
    dbgap_df = clean_newlines(dbgap_df, exclude_cols=None)

    # Clean HTML characters
    dbgap_df = clean_html_entities(dbgap_df, exclude_cols=['description'])

    # Tag storage distribution based on subset CSV files
    dbgap_df = tag_storage_distribution(dbgap_df)

    # Export final merged df as CSV 
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    dbgap_df.to_csv(output_path, index=False, na_rep='')

    print(f"\nSuccess! dbGaP data saved to {output_path}.\n")



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    # Gather, process, and save dbgap dataset metadata
    gather_dbgap_data(config.DBGAP_INPUT_CSV)
