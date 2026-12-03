"""
gather_dryad_data.py
2026-12-03 ZD

This module defines primary function gather_dryad_data that gathers metadata for
datasets in the Dryad repository (https://datadryad.org/) using the Dryad API.
No input file is required. The search is defined by default parameters in 
config.py: datasets related to the National Institutes of Health organization 
(ROR https://ror.org/01cwqze88) that match the search term "Cancer".

The workflow follows these steps:
1. Page through the Dryad search API and save the raw JSON results
2. Resolve primary article DOIs to PubMed IDs using NCBI's E-utilities
3. Link NCI core projects and DOCs using the project and program intermediates
4. Map Dryad fields to the INS dataset data model and save dryad_datasets.csv

The intermediate dryad_datasets.csv is finalized with `package_output_data.py`
into a TSV ready for loading within INS. Intermediate files are saved at each
step and reused if they already exist.

Note: The Dryad API is open and does not require an API key.
"""

import json
import os
import re
import time
import uuid
from urllib.parse import urljoin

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


# Namespace shared with other INS datasets for deterministic UUID5 values
UUID_NAMESPACE = uuid.UUID('12345678-1234-5678-1234-567812345678')

# Columns of the intermediate CSV. Standard INS dataset columns come first. 
# Extra columns are kept for troubleshooting and dropped during packaging
DATASET_COLUMNS = [
    'type', 'dataset_uuid', 'dataset_source_repo', 'dataset_title', 
    'description', 'dataset_source_id', 'dataset_source_url', 'PI_name', 'GPA', 
    'dataset_doc', 'dataset_pmid', 'funding_source', 'release_date', 
    'limitations_for_reuse', 'assay_method', 'study_type', 'primary_disease', 
    'participant_count', 'sample_count', 'study_links', 'related_genes', 
    'related_diseases', 'related_terms',
]
EXTRA_COLUMNS = [
    'program_id', 'primary_article_doi', 'nci_funded', 'funders_raw',
]

# NIH award number: optional type digit, activity code, institute code and
# serial number, e.g. 5R01CA237037-05 or "P50 CA254865". Intramural activity
# codes start with "ZI", e.g. ZIABC011798
AWARD_PATTERN = re.compile(
    r'(?<![A-Za-z0-9])\d?(ZI[A-Z]|[A-Z][A-Z0-9]\d)\s?-?([A-Z]{2})\s?-?(\d{5,6})(?!\d)')

# Institute code of the National Cancer Institute in extramural award numbers
NCI_INSTITUTE_CODE = 'CA'



def get_dryad_page(url:str, params:dict=None):
    """Request one page of Dryad API results as JSON with retries on transient 
    network errors, rate limiting (429) and server errors (5xx).

    Args:
        url (str): Dryad API URL
        params (dict, optional): Query parameters. Not needed when the url is 
            a complete link provided by the API.

    Returns:
        dict: JSON response

    Raises:
        RuntimeError: If the request fails or the response is not JSON.
    """

    headers = {'Accept': 'application/json', 
               'User-Agent': config.DRYAD_USER_AGENT}

    max_retries = 5
    for attempt in range(max_retries):
        wait = 2 ** attempt * 2
        try:
            response = requests.get(url, params=params, headers=headers, 
                                    timeout=60)
        except (requests.exceptions.ConnectionError,
                requests.exceptions.Timeout) as exc:
            error = exc.__class__.__name__
        else:
            if response.status_code == 429 or response.status_code >= 500:
                error = f"HTTP {response.status_code}"
                retry_after = response.headers.get('Retry-After', '')
                if retry_after.isdigit():
                    wait = min(int(retry_after), 120)
            else:
                response.raise_for_status()
                try:
                    return response.json()
                except ValueError as exc:
                    raise RuntimeError(f"Dryad API returned a non-JSON "
                                       f"response for {response.url}") from exc

        if attempt < max_retries - 1:
            tqdm.write(f"Warning: Dryad request failed ({error}) on attempt "
                       f"{attempt + 1}/{max_retries}, retrying in {wait}s...")
            time.sleep(wait)

    raise RuntimeError(f"Dryad API request failed after {max_retries} "
                       f"attempts ({error}): {url}")



def get_dryad_search_records(org_ror:str, search_term:str, per_page:int):
    """Page through Dryad search results and return all dataset records.

    Args:
        org_ror (str): ROR URL of the organization to search
        search_term (str): Search term
        per_page (int): Records per page (Dryad allows a maximum of 100)

    Returns:
        list: Raw dataset record dictionaries, deduplicated by identifier
    """

    url = config.DRYAD_API_URL
    params = {'org': org_ror, 'q': search_term, 'per_page': per_page, 'page': 1}

    records = []
    total = None

    with tqdm(desc="Fetching Dryad pages", ncols=80) as pbar:
        while url:
            page = get_dryad_page(url, params)
            total = page.get('total', total)
            records.extend(page.get('_embedded', {}).get('stash:datasets', []))
            pbar.update(1)

            # Next link is relative and already includes all query parameters
            next_href = page.get('_links', {}).get('next', {}).get('href')
            url = urljoin(config.DRYAD_API_URL, next_href) if next_href else None
            params = None

            # Be polite to the API between pages
            if url:
                time.sleep(1)

    # Datasets published during paging can shift results. Keep the first of each
    seen = set()
    unique_records = []
    for record in records:
        identifier = record.get('identifier')
        if identifier not in seen:
            seen.add(identifier)
            unique_records.append(record)
    if len(unique_records) < len(records):
        print(f"Removed {len(records) - len(unique_records)} duplicate records "
              f"returned across pages.")

    if total is not None and len(unique_records) != total:
        print(f"WARNING: Dryad reported {total} total results but "
              f"{len(unique_records)} unique records were collected. Rerun "
              f"with overwrite_intermeds=True if results changed while paging.")

    return unique_records



def clean_newlines(text):
    """Replace newline-type characters in a string with a single space."""

    if not isinstance(text, str):
        return text
    return re.sub(r'\s*[\r\n\u2028\u2029]+\s*', ' ', text).strip()



def strip_doi_prefix(identifier:str):
    """Remove the 'doi:' prefix from a Dryad identifier, e.g. 
    'doi:10.5061/dryad.abc' becomes '10.5061/dryad.abc'."""

    return re.sub(r'^doi:\s*', '', identifier or '', flags=re.IGNORECASE).strip()



def format_author_names(authors:list):
    """Join author names as 'First Last' in author order, separated by ';'.
    Dryad omits the order of the first author, so a missing order sorts first."""

    names = []
    for author in sorted(authors or [], key=lambda a: a.get('order') or 0):
        name = ' '.join(part.strip() for part in 
                        [author.get('firstName') or '', author.get('lastName') or '']
                        if part.strip())
        # Semicolons delimit list-like values in INS
        name = name.replace(';', ',')
        if name:
            names.append(name)

    return ';'.join(names)



def format_related_terms(keywords:list):
    """Join unique author-provided keywords, separated by ';'. Keywords that 
    contain semicolons are split to avoid breaking the list-like format."""

    terms = []
    for keyword in keywords or []:
        for term in str(keyword).split(';'):
            term = term.strip()
            if term and term not in terms:
                terms.append(term)

    return ';'.join(terms)



def normalize_related_link(identifier:str):
    """Convert a Dryad related work identifier to a URL. DOIs are resolved 
    through doi.org. Identifiers that are not a DOI or URL return None.

    Identifiers are free text entered by depositors, so whitespace and trailing 
    punctuation are removed and Proofpoint URL Defense wrappers are unwrapped.
    """

    identifier = re.sub(r'\s+', '', identifier or '').rstrip('.,')
    wrapped = re.match(r'^https?://urldefense(?:\.proofpoint)?\.com/v3/__(.+?)__;', 
                       identifier, flags=re.IGNORECASE)
    if wrapped:
        identifier = wrapped.group(1)
    if re.match(r'^https?://', identifier, flags=re.IGNORECASE):
        return identifier
    doi = strip_doi_prefix(identifier)
    if re.match(r'^10\.\d{4,9}/\S+$', doi):
        return 'https://doi.org/' + doi
    return None



def get_primary_article_doi(related_works:list):
    """Get the DOI of the primary article from Dryad related works, if any."""

    for work in related_works or []:
        if work.get('relationship') != 'primary_article':
            continue
        identifier = (work.get('identifier') or '').strip()
        doi = re.sub(r'^https?://(dx\.)?doi\.org/', '', identifier, 
                     flags=re.IGNORECASE)
        doi = strip_doi_prefix(doi)
        if re.match(r'^10\.\d{4,9}/\S+$', doi):
            return doi

    return ''



def get_study_links(related_works:list):
    """Get URLs for all related works, primary article first, separated by ';'."""

    # Stable sort places primary articles first
    sorted_works = sorted(related_works or [], 
                          key=lambda w: w.get('relationship') != 'primary_article')
    links = []
    for work in sorted_works:
        link = normalize_related_link(work.get('identifier'))
        if link and link not in links:
            links.append(link.replace(';', '%3B'))

    return ';'.join(links)



def is_nci_funder(funder:dict):
    """True if a Dryad funder entry is the National Cancer Institute, matched 
    by ROR or name."""

    organization = (funder.get('organization') or '').lower()
    return (funder.get('identifier') == config.DRYAD_NCI_ROR
            or 'national cancer institute' in organization)



def get_nci_core_projects(funders:list):
    """Extract normalized NCI core project IDs from Dryad funder award numbers.

    Researchers enter award numbers as free text, e.g. '5R01CA237037-05' or 
    'P50 CA254865-01'. These are normalized to the core project format used in 
    INS (activity code + institute code + 6 digit serial, e.g. R01CA237037).
    Extramural awards are kept when the institute code is CA, whichever funder 
    was entered. Intramural awards are kept when the funder is NCI.

    Args:
        funders (list): Dryad funder dictionaries for one dataset

    Returns:
        list: Unique core project IDs in order of appearance
    """

    projects = []
    for funder in funders or []:
        nci = is_nci_funder(funder)
        for match in AWARD_PATTERN.finditer(funder.get('awardNumber') or ''):
            activity, institute, serial = match.groups()
            intramural = activity.startswith('ZI')
            if (intramural and nci) or (not intramural and institute == NCI_INSTITUTE_CODE):
                project = activity + institute + serial.zfill(6)
                if project not in projects:
                    projects.append(project)

    return projects



def format_funders_raw(funders:list):
    """Summarize funder names and original award numbers for troubleshooting."""

    entries = []
    for funder in funders or []:
        organization = (funder.get('organization') or '').strip()
        award = (funder.get('awardNumber') or '').strip()
        entries.append(f"{organization}: {award}" if award else organization)

    return ' | '.join(entries)



def is_nci_funded(funders:list, core_projects:list):
    """True if a dataset has an NCI funder entry or an NCI core project."""

    return bool(core_projects) or any(is_nci_funder(f) for f in funders or [])



def get_pmid_for_doi(doi:str):
    """Search PubMed for article DOI and return list of matching PMIDs."""

    handle = Entrez.esearch(db='pubmed', term=f'"{doi}"[AID]', retmax=5)
    record = Entrez.read(handle)
    handle.close()

    return [str(pmid) for pmid in record['IdList']]



def get_pmids_for_dois(dois:list, mapping_path:str, overwrite_intermeds:bool=False):
    """Map article DOIs to PubMed IDs with NCBI E-utilities. 

    Dryad does not provide PMIDs, so the DOI of each primary article is 
    searched in PubMed. A PMID is kept only when the DOI matches exactly one 
    PubMed record. Results are saved as a checkpoint and only DOIs missing 
    from an existing checkpoint are searched again.

    Args:
        dois (list): Article DOIs to resolve
        mapping_path (str): Path of the checkpoint CSV with columns doi, pmid, 
            pubmed_matches
        overwrite_intermeds (bool): Search all DOIs again even if a checkpoint 
            exists

    Returns:
        dict: DOI to PMID. DOIs without exactly one match map to ''.
    """

    Entrez.email = os.environ.get('NCBI_EMAIL', 'your-email@example.com')
    Entrez.api_key = os.environ.get('NCBI_API_KEY', '')
    Entrez.max_tries = 3
    Entrez.sleep_between_tries = 2
    if not Entrez.api_key:
        print("Warning: No NCBI_API_KEY found. Searches will be slower.")
    delay = 0.11 if Entrez.api_key else 0.34

    # Load checkpoint of previously searched DOIs
    mapping = {}
    if os.path.exists(mapping_path) and not overwrite_intermeds:
        checkpoint = pd.read_csv(mapping_path, dtype=str, keep_default_na=False)
        mapping = dict(zip(checkpoint['doi'], 
                           zip(checkpoint['pmid'], checkpoint['pubmed_matches'])))
        print(f"Loaded {len(mapping)} DOI-PMID mappings from {mapping_path}")

    # Search only unresolved DOIs
    dois_to_search = [doi for doi in dict.fromkeys(dois) if doi not in mapping]
    failed = []
    for doi in tqdm(dois_to_search, desc="Finding PMIDs for DOIs", ncols=80):
        try:
            pmids = get_pmid_for_doi(doi)
        except Exception as exc:
            tqdm.write(f"Warning: PubMed search failed for {doi}: {exc}")
            failed.append(doi)
            continue
        mapping[doi] = (pmids[0] if len(pmids) == 1 else '', str(len(pmids)))
        time.sleep(delay)

    if dois_to_search:
        os.makedirs(os.path.dirname(mapping_path), exist_ok=True)
        pd.DataFrame([(doi, pmid, matches) for doi, (pmid, matches) in mapping.items()],
                     columns=['doi', 'pmid', 'pubmed_matches']
                     ).to_csv(mapping_path, index=False)

    if failed:
        print(f"WARNING: PubMed search failed for {len(failed)} DOIs. They will "
              f"be searched again on the next run.")

    unique_dois = set(dois)
    resolved = {doi: pmid for doi, (pmid, _) in mapping.items() 
                if doi in unique_dois}
    print(f"PMIDs found for {sum(bool(p) for p in resolved.values())} of "
          f"{len(unique_dois)} primary article DOIs.")

    return resolved



def get_docs_for_projects(core_projects_list:list):
    """Link NCI core projects to programs and DOCs using the project and
    program intermediates, as done for other gathered datasets.

    Args:
        core_projects_list (list): One list of core project IDs per dataset

    Returns:
        tuple: Two lists with one value per dataset, program_ids and docs, as
            sorted unique semicolon-separated strings. Blank if not mapped.
    """

    print(f"---\nLinking Dryad datasets with NCI DOCs via programs and projects...")

    blank = [''] * len(core_projects_list)

    project_path = config.PROJECTS_INTERMED_PATH
    program_path = config.PROGRAMS_INTERMED_PATH
    for path in (project_path, program_path):
        if not os.path.exists(path):
            print(f"Warning: {path} not available. DOCs not mapped.")
            return blank, blank

    df_project = pd.read_csv(project_path, dtype=str)
    df_program = pd.read_csv(program_path, dtype=str)

    if not {'project_id', 'program.program_id'}.issubset(df_project.columns) \
            or not {'program_id', 'doc'}.issubset(df_program.columns):
        print("Warning: Project or program CSV missing required columns. "
              "DOCs not mapped.")
        return blank, blank

    # Projects can belong to more than one program. DOCs can list several values
    project_programs = (df_project.dropna(subset=['project_id', 'program.program_id'])
                        .groupby('project_id')['program.program_id'].agg(set))
    program_docs = {program: set(str(doc).split(';')) for program, doc 
                    in zip(df_program['program_id'], df_program['doc']) 
                    if pd.notna(doc)}

    program_ids, docs = [], []
    for core_projects in core_projects_list:
        programs = set().union(*(project_programs.get(p, set()) 
                                 for p in core_projects))
        doc_values = set().union(*(program_docs.get(p, set()) for p in programs))
        program_ids.append(';'.join(sorted(programs)))
        docs.append(';'.join(sorted(d.strip() for d in doc_values if d.strip())))

    print(f"Done! NCI DOCs mapped to Dryad datasets.\n"
          f"Datasets with a mapped DOC:     {sum(bool(d) for d in docs)}")

    return program_ids, docs



def build_dryad_dataframe(records:list, pmid_map:dict=None, 
                          program_ids:list=None, docs:list=None):
    """Map raw Dryad dataset records to the INS dataset data model.

    Args:
        records (list): Raw Dryad dataset records
        pmid_map (dict, optional): Primary article DOI to PMID
        program_ids (list, optional): Program IDs, one per record
        docs (list, optional): DOCs, one per record

    Returns:
        pd.DataFrame: One row per dataset with DATASET_COLUMNS + EXTRA_COLUMNS
    """

    pmid_map = pmid_map or {}
    rows = []

    for i, record in enumerate(records):
        doi = strip_doi_prefix(record.get('identifier'))
        funders = record.get('funders') or []
        related_works = record.get('relatedWorks') or []
        core_projects = get_nci_core_projects(funders)
        article_doi = get_primary_article_doi(related_works)

        rows.append({
            'type': 'dryad_dataset',
            'dataset_uuid': uuid.uuid5(UUID_NAMESPACE, '||'.join(['Dryad', doi])),
            'dataset_source_repo': 'Dryad',
            'dataset_title': clean_newlines(record.get('title') or ''),
            'description': clean_newlines(record.get('abstract') or ''),
            'dataset_source_id': doi,
            'dataset_source_url': f"https://datadryad.org/dataset/doi:{doi}",
            'PI_name': format_author_names(record.get('authors')),
            'GPA': '',
            'dataset_doc': docs[i] if docs else '',
            'dataset_pmid': pmid_map.get(article_doi, ''),
            'funding_source': ';'.join(core_projects),
            'release_date': record.get('publicationDate') or '',
            'limitations_for_reuse': '',
            'assay_method': '',
            'study_type': '',
            'primary_disease': 'Not Reported',
            'participant_count': '',
            'sample_count': '',
            'study_links': get_study_links(related_works),
            'related_genes': '',
            'related_diseases': '',
            'related_terms': format_related_terms(record.get('keywords')),
            'program_id': program_ids[i] if program_ids else '',
            'primary_article_doi': article_doi,
            'nci_funded': is_nci_funded(funders, core_projects),
            'funders_raw': clean_newlines(format_funders_raw(funders)),
        })

    return pd.DataFrame(rows, columns=DATASET_COLUMNS + EXTRA_COLUMNS)



def gather_dryad_data(overwrite_intermeds:bool=False):
    """Main function for the Dryad data gathering workflow. Uses the Dryad API 
    to find datasets for the organization and search term defined in config.py,
    then maps them to the INS dataset data model.

    Input and output filepaths are handled in config.py

    Args:
        overwrite_intermeds: Rerun all steps, even if intermediate files 
            already exist (default False). False saves time and avoids 
            unnecessary repeated API calls.

    Returns:
        pd.DataFrame: Processed Dryad dataset metadata
    """

    print(f"\n---\nDATASETS - DRYAD:\n"
          f"Gathering, formatting, and saving Dryad data...\n---\n")

    # Define paths from config
    raw_json_path = config.DRYAD_RAW_JSON_PATH
    pmid_mapping_path = config.DRYAD_PMID_MAPPING_PATH
    output_csv = config.DRYAD_INTERMED_CSV

    # Create directories if they don't exist
    for path in [raw_json_path, pmid_mapping_path, output_csv]:
        os.makedirs(os.path.dirname(path), exist_ok=True)

    # Load or create raw Dryad API results intermediate
    if os.path.exists(raw_json_path) and not overwrite_intermeds:
        print(f"Existing Dryad API results loaded from {raw_json_path}")
        with open(raw_json_path, 'r', encoding='utf-8') as f:
            records = json.load(f)
    else:
        print(f"Searching Dryad for '{config.DRYAD_SEARCH_TERM}' datasets related "
              f"to {config.DRYAD_ORG_ROR}...")
        records = get_dryad_search_records(config.DRYAD_ORG_ROR, 
                                           config.DRYAD_SEARCH_TERM, 
                                           config.DRYAD_PER_PAGE)

        # Save raw results checkpoint
        print(f"Done! Saving raw Dryad API results to {raw_json_path}")
        with open(raw_json_path, 'w', encoding='utf-8') as f:
            json.dump(records, f, indent=2, ensure_ascii=False)

    print(f"Dryad records loaded: {len(records)}")

    # Optionally keep only NCI-funded datasets
    if config.DRYAD_NCI_FUNDED_ONLY:
        records = [r for r in records if is_nci_funded(
            r.get('funders'), get_nci_core_projects(r.get('funders')))]
        print(f"Kept {len(records)} NCI-funded Dryad records.")

    # Find PMIDs of primary articles
    print(f"---\nMapping primary article DOIs to PubMed IDs...")
    article_dois = [d for d in (get_primary_article_doi(r.get('relatedWorks')) 
                                for r in records) if d]
    pmid_map = get_pmids_for_dois(article_dois, pmid_mapping_path, 
                                  overwrite_intermeds)

    # Pull DOC from projects and programs
    core_projects_list = [get_nci_core_projects(r.get('funders')) for r in records]
    program_ids, docs = get_docs_for_projects(core_projects_list)

    # Map to INS data model
    print(f"---\nCleaning and formatting Dryad datasets...")
    df = build_dryad_dataframe(records, pmid_map, program_ids, docs)

    # Save results
    df.to_csv(output_csv, index=False, encoding='utf-8')

    print(f"\n\nSuccess! Dryad datasets saved to {output_csv}.\n"
          f"Total Dryad dataset records:    {len(df)}")

    return df



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    # Run main workflow
    gather_dryad_data(overwrite_intermeds=False)
