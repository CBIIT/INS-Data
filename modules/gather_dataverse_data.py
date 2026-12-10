"""
gather_dataverse_data.py
2026-12-09 ZD

This module defines primary function gather_dataverse_data that gathers
metadata for datasets in the Harvard Dataverse repository
(https://dataverse.harvard.edu/) using the Dataverse Search and Native APIs.
No input file is required. The search is defined by default parameters in
config.py: datasets hosted in the Harvard Dataverse root collection or its
child collections that match the exact phrase "National Cancer Institute".
Records harvested from other repositories are excluded because they have no
Harvard Dataverse page. No data files are requested.

The workflow follows these steps:
1. Page through the Dataverse Search API and save the raw JSON results
2. Get and validate the latest published metadata of each search result
3. Map Dataverse fields to the INS dataset data model
4. Resolve related publication DOIs to PubMed IDs using NCBI's E-utilities
5. Link NCI core projects and DOCs using the project and program intermediates
6. Save dataverse_datasets.csv

The intermediate dataverse_datasets.csv is finalized with
`package_output_data.py` into a TSV ready for loading within INS. Intermediate
files are saved at each step and reused if they already exist.

Note: The Dataverse API is open and does not require an API key. The saved
search records its settings. Published metadata must match the saved search, so
a changed search or record requires a new DATAVERSE_VERSION in config.py.
"""

import html
import json
import os
import re
import time
import uuid
from datetime import date
from urllib.parse import quote, unquote, urlsplit

import nh3
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from tqdm import tqdm   # for progress bars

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
    'entity_id', 'version_id', 'collection', 'publication_dois_to_resolve',
    'program_id',
]

# NCBI E-utilities, used to verify PubMed IDs for related publication DOIs
EUTILS_API = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'

# Placeholder for records without a description
NO_DESCRIPTION = 'No description provided within dataset source: Dataverse'

# Rich text kept in descriptions. Other tags are removed but their text is kept
DESCRIPTION_TAGS = {
    'a', 'b', 'blockquote', 'br', 'code', 'div', 'em', 'h1', 'h2', 'h3', 'h4',
    'h5', 'h6', 'hr', 'i', 'li', 'ol', 'p', 'pre', 'strong', 'sub', 'sup',
    'table', 'tbody', 'td', 'th', 'thead', 'tr', 'u', 'ul',
}

# Metadata values that are placeholders rather than related terms
EXCLUDED_TERMS = {'dataset', 'other'}

# NIH award number: optional type digit, activity code, institute code and
# serial number, e.g. 5R01CA237037-05 or "P50 CA254865". Intramural activity
# codes start with "ZI", e.g. ZIABC011798
AWARD_PATTERN = re.compile(
    r'(?<![A-Za-z0-9])\d?(ZI[A-Z]|[A-Z][A-Z0-9]\d)\s?-?([A-Z]{2})\s?-?(\d{5,6})(?!\d)')

# Institute code of the National Cancer Institute in extramural award numbers
NCI_INSTITUTE_CODE = 'CA'

# Non-US institutes also named "National Cancer Institute" that match the search
NON_US_NCI_PATTERN = re.compile(
    r'\b(?:regina elena|irccs|ircss|pascale|milano?|napoli|naples|aviano|'
    r'italy|italia|rome|roma|egypt|cairo|iran|tehran|acecr|thailand|bangkok|'
    r'lithuania|vilnius|slovakia|bratislava|brazil|brasil|ukraine|kyiv|japan|'
    r'korea|colombia|malaysia|sri lanka|sudan)\b', flags=re.IGNORECASE)

# Persistent identifiers and links found in Dataverse metadata and citations
DOI_PATTERN = re.compile(r'^10\.\d{4,9}/\S+$')
URL_PATTERN = re.compile(r'https?://[^\s<>"\']+', flags=re.IGNORECASE)
CITATION_DOI_PATTERN = re.compile(
    r'(?:\bdoi:\s*|https?://(?:dx\.)?doi\.org/)10\.\d{4,9}/[^\s<>"\']+',
    flags=re.IGNORECASE)
CITATION_PMID_PATTERN = re.compile(r'\bPMID\s*:\s*([1-9]\d*)\b', flags=re.IGNORECASE)
PMID_PATTERN = re.compile(r'[1-9]\d*')

# Only complete dates are used as release dates
DATE_PATTERN = re.compile(r'\d{4}-\d{2}-\d{2}')



def build_dataverse_session():
    """Create a requests session with Dataverse headers and retries on rate
    limiting (429) and server errors (5xx)."""

    session = requests.Session()
    session.headers.update({'User-Agent': config.DATAVERSE_USER_AGENT})
    session.mount('https://', HTTPAdapter(max_retries=Retry(
        total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))))

    return session



def get_json(session, url:str, **params):
    """Request a URL and return its JSON response.

    Raises:
        requests.HTTPError: If the request fails. The message omits query
            parameters, which can include the optional NCBI API key.
    """

    response = session.get(url, params=params, timeout=60)
    if not response.ok:
        raise requests.HTTPError(f"{response.status_code} {response.reason}: {url}")

    return response.json()



def get_dataverse_data(session, endpoint:str, **params):
    """Return the data of a Dataverse API response.

    Raises:
        ValueError: If Dataverse reports an unsuccessful request.
    """

    body = get_json(session, f"{config.DATAVERSE_API_URL}/{endpoint}", **params)
    if body['status'] != 'OK':
        raise ValueError(f"Dataverse {endpoint}: {body.get('message', body['status'])}")

    return body['data']



def save_json(path:str, data):
    """Write JSON to a temporary file first so an interrupted run never leaves
    a partial checkpoint that later runs would reuse."""

    tmp_path = path + '.tmp'
    with open(tmp_path, 'w', encoding='utf-8') as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
        f.write('\n')
    os.replace(tmp_path, path)



def get_dataverse_search_records(session, raw_json_path:str):
    """Load the saved Dataverse search, or page through the Search API and
    save every result once all pages are complete.

    Args:
        session (requests.Session): Session with Dataverse headers
        raw_json_path (str): Path of the saved search results

    Returns:
        list: Search result dictionaries, one per Dataverse dataset entity

    Raises:
        ValueError: If the saved search used other settings, if pages are
            incomplete, repeated or changed while paging, or if a dataset
            persistent ID is not a DOI or appears more than once.
    """

    params = {**config.DATAVERSE_SEARCH_PARAMS, 'show_entity_ids': 'true'}
    signature = {'api': config.DATAVERSE_API_URL, 'params': params}

    # Reuse a saved search only if it was made with the same settings
    if os.path.exists(raw_json_path):
        with open(raw_json_path, 'r', encoding='utf-8') as f:
            snapshot = json.load(f)
        if snapshot['search'] != signature:
            raise ValueError("Dataverse search settings changed; set a new DATAVERSE_VERSION.")
        print(f"Existing Dataverse API results loaded from {raw_json_path}")
        return snapshot['items']

    items, seen_entities, seen_pids = [], set(), set()
    total = None
    while total is None or len(items) < total:
        page = get_dataverse_data(session, 'search', **params, start=len(items))
        if total is None:
            total = page['total_count']
        hits = page['items']

        # Stop if results changed while paging instead of saving a partial search
        if (page['start'] != len(items) or page['total_count'] != total
                or page['count_in_response'] != len(hits) or len(items) + len(hits) > total
                or (not hits and len(items) < total)):
            raise ValueError(f"Incomplete or changing Dataverse search at offset {len(items)}")

        # Each hosted dataset has one entity ID and one DOI
        for hit in hits:
            entity = hit['entity_id']
            _, identity = get_dataset_identity(hit['global_id'])
            if (not isinstance(entity, int) or entity in seen_entities or identity in seen_pids
                    or hit['type'] != 'dataset' or hit['versionState'] != 'RELEASED'):
                raise ValueError(f"Unexpected or repeated Dataverse search hit: {entity}")
            seen_entities.add(entity)
            seen_pids.add(identity)
        items.extend(hits)

    # Save raw results checkpoint
    print(f"Done! Saving raw Dataverse API results to {raw_json_path}")
    save_json(raw_json_path, {'search': signature, 'items': items})

    return items



def get_published_version(session, versions_dir:str, hit:dict):
    """Load or request the latest published metadata of one search result.
    Each response is saved separately so an interrupted run can resume.

    Args:
        session (requests.Session): Session with Dataverse headers
        versions_dir (str): Directory of saved published metadata
        hit (dict): Dataverse search result

    Returns:
        dict: Dataverse dataset version metadata, without files

    Raises:
        ValueError: If the metadata no longer matches the saved search, so a
            stale search is never mixed with newer metadata.
    """

    entity, version = int(hit['entity_id']), int(hit['versionId'])
    path = os.path.join(versions_dir, f"{entity}-{version}.json")
    if os.path.exists(path):
        with open(path, 'r', encoding='utf-8') as f:
            data = json.load(f)
    else:
        data = get_dataverse_data(session, f"datasets/{entity}/versions/:latest-published",
                                  excludeFiles='true')

    if (data['datasetId'] != entity or data['id'] != version or data['versionState'] != 'RELEASED'
            or data['datasetPersistentId'] != hit['global_id']):
        raise ValueError(f"Dataverse entity {entity} no longer matches the search snapshot; "
                         "check the record and start a new DATAVERSE_VERSION.")

    if not os.path.exists(path):
        os.makedirs(versions_dir, exist_ok=True)
        save_json(path, data)

    return data



def get_dataset_identity(pid:str):
    """Split a Dataverse persistent identifier into a source ID and identity.
    Harvard Dataverse identifies hosted datasets by DOI. Legacy Handles are
    kept only as alternative persistent IDs.

    Returns:
        tuple: dataset_source_id (bare DOI as supplied) and the identity used
            for UUIDs and duplicate checks ('doi:' plus the lowercase DOI)

    Raises:
        ValueError: If the identifier is missing or is not a DOI.
    """

    scheme, _, value = pid.partition(':')
    if scheme == 'doi' and DOI_PATTERN.fullmatch(value):
        return value, 'doi:' + value.lower()

    raise ValueError(f"Unsupported or missing Dataverse persistent identifier: {pid!r}")



def get_block_fields(version:dict, block:str):
    """Values of one metadata block keyed by field name. Unwraps the Native
    API's typed values, including repeated compound fields."""

    result = {}
    for field in version['metadataBlocks'].get(block, {}).get('fields', []):
        value = field['value']
        if field['typeClass'] == 'compound':
            value = [{key: child['value'] for key, child in entry.items()}
                     for entry in (value if isinstance(value, list) else [value])]
        result[field['typeName']] = value

    return result



def unique_terms(*values):
    """Distinct non-blank terms in order of appearance, ignoring case and
    'N/A'. The first spelling of each term is kept."""

    found = {}
    for value in values:
        for item in value if isinstance(value, list) else [value]:
            if item:
                text = ' '.join(item.split())
                if text and text.casefold() != 'n/a':
                    found.setdefault(text.casefold(), text)

    return list(found.values())



def plain_text(markup:str):
    """Text of HTML markup, without tags or unsafe content."""

    clean = nh3.clean(markup or '', clean_content_tags={'iframe', 'script', 'style'})
    return html.unescape(re.sub(r'<[^>]+>', ' ', clean)).strip()



def format_description(description:str, base_url:str):
    """Keep safe rich text and encode characters preserved by INS packaging.

    Args:
        description (str): Description HTML
        base_url (str): Dataset URL used to resolve relative links

    Returns:
        str: Single-line ASCII HTML, or NO_DESCRIPTION if no text remains
    """

    clean = nh3.clean(
        description or '', tags=DESCRIPTION_TAGS,
        attributes={'a': {'href'}, 'td': {'colspan', 'rowspan'}, 'th': {'colspan', 'rowspan'}},
        clean_content_tags={'iframe', 'script', 'style'},
        url_schemes={'http', 'https', 'mailto'},
        url_relative=('rewrite_with_base', base_url))
    clean = re.sub(r'\s*[\r\n\u2028\u2029]+\s*', ' ', clean).strip()
    if not plain_text(clean):
        return NO_DESCRIPTION

    return clean.replace("'", '&#39;').encode('ascii', 'xmlcharrefreplace').decode()



def format_release_date(version:dict):
    """Publication date, or distribution date, as MM/DD/YYYY. Partial dates
    and release timestamps are not used."""

    for key in ('publicationDate', 'distributionDate'):
        value = version.get(key) or ''
        if DATE_PATTERN.fullmatch(value):
            return date.fromisoformat(value).strftime('%m/%d/%Y')

    return ''



def normalize_doi(identifier:str):
    """Return a bare DOI from a DOI, 'doi:' identifier or doi.org URL, or ''."""

    doi = re.sub(r'\s+', '', identifier or '').rstrip('.,')
    if re.match(r'https?://(?:dx\.)?doi\.org(?::\d+)?/', doi, flags=re.IGNORECASE):
        doi = unquote(urlsplit(doi).path.lstrip('/'))
    else:
        doi = re.sub(r'^doi:', '', doi, flags=re.IGNORECASE)
    return doi if DOI_PATTERN.fullmatch(doi) else ''



def trim_citation(value:str):
    """Remove zero-width spaces, trailing punctuation and unmatched closing
    parentheses from a DOI or URL found in citation text."""

    value = value.strip('\u200b').rstrip('.,;')
    while value.endswith(')') and value.count(')') > value.count('('):
        value = value[:-1]

    return value



def format_doi_url(doi:str):
    """doi.org URL of a DOI. Older article DOIs can contain angle brackets and
    the INS list delimiter, so these are percent-encoded."""

    return 'https://doi.org/' + quote(doi, safe='/():+-._')



def get_publication_refs(publications:list, source_id:str):
    """Find study links, PubMed IDs and DOIs of related publications.

    Args:
        publications (list): Dataverse 'publication' compound field values
        source_id (str): Dataset source ID, excluded from publication DOIs

    Returns:
        tuple: Lists of study links, PMIDs given in the metadata, and lowercase
            publication DOIs without a PMID that need a PubMed search
    """

    links, pmids, unresolved = [], [], []
    for pub in publications:
        kind = (pub.get('publicationIDType') or '').lower()
        identifier = (pub.get('publicationIDNumber') or '').strip().strip('\u200b')
        citation = html.unescape(pub.get('publicationCitation') or '').replace('\u200b', '')

        # Collect links from the URL, identifier and citation text
        pub_links = URL_PATTERN.findall(html.unescape(pub.get('publicationURL') or ''))
        if kind == 'url':
            pub_links += URL_PATTERN.findall(identifier)
        pub_links += URL_PATTERN.findall(citation)

        # Collect PMIDs and DOIs given directly in the metadata
        ids = CITATION_PMID_PATTERN.findall(citation)
        if kind == 'pmid' and PMID_PATTERN.fullmatch(identifier):
            ids.append(identifier)
        dois = [normalize_doi(identifier)] if kind == 'doi' else []
        dois += [normalize_doi(trim_citation(d)) for d in CITATION_DOI_PATTERN.findall(citation)]

        # PubMed and doi.org links are kept as PMIDs and DOIs instead
        for link in map(trim_citation, pub_links):
            parts = urlsplit(link)
            pmid = None
            if parts.hostname == 'pubmed.ncbi.nlm.nih.gov':
                pmid = re.fullmatch(r'/([1-9]\d*)/?', parts.path)
            elif parts.hostname in {'www.ncbi.nlm.nih.gov', 'ncbi.nlm.nih.gov'}:
                pmid = re.fullmatch(r'/pubmed/([1-9]\d*)/?', parts.path)
            if pmid:
                ids.append(pmid[1])
            elif parts.hostname in {'doi.org', 'dx.doi.org'}:
                dois.append(normalize_doi(link))
            else:
                links.append(link)

        # The dataset's own DOI is not a publication
        for doi in unique_terms(dois):
            if doi.casefold() != source_id.casefold():
                links.append(format_doi_url(doi))
                if not ids:
                    unresolved.append(doi.lower())
        pmids.extend(ids)
        links.extend(f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" for pmid in unique_terms(ids))

    return unique_terms(links), unique_terms(pmids), unique_terms(unresolved)



def get_nci_core_projects(funding:list):
    """Find NCI core project IDs in award numbers. Extramural awards need the
    NCI institute code. Intramural awards need a US NCI funder name.

    Args:
        funding (list): Dictionaries with 'funder' name and 'award' number

    Returns:
        list: Unique core project IDs, e.g. R01CA123456
    """

    projects = []
    for entry in funding:
        name = (entry.get('funder') or {}).get('name') or ''
        nci = any('national cancer institute' in part.lower() and not NON_US_NCI_PATTERN.search(part)
                  for part in re.split(r';|\bAND\b|#', name))
        award = (entry.get('award') or {}).get('number') or ''
        for match in AWARD_PATTERN.finditer(award):
            activity, institute, serial = match.groups()
            intramural = activity.startswith('ZI')
            if (intramural and nci) or (not intramural and institute == NCI_INSTITUTE_CODE):
                projects.append(activity + institute + serial.zfill(6))

    return list(dict.fromkeys(projects))



def map_dataverse_record(hit:dict, version:dict):
    """Map one Dataverse search result and its published metadata to the INS
    dataset data model.

    Args:
        hit (dict): Dataverse search result
        version (dict): Published metadata of the search result

    Returns:
        dict: One dataset row. PMIDs and publication DOIs are lists until
            build_dataverse_dataframe adds PubMed search results.
    """

    citation = get_block_fields(version, 'citation')
    bio = get_block_fields(version, 'biomedical')
    source_id, identity = get_dataset_identity(hit['global_id'])

    # Harvard Dataverse landing page of the dataset, opened by persistent ID
    source_url = (f"{config.DATAVERSE_DATASET_URL}"
                  f"?persistentId={quote(hit['global_id'], safe=':/')}")

    title = citation.get('title') or hit['name']
    if not title.strip():
        raise ValueError(f"Dataverse dataset {source_id} has no title")

    # Multiple descriptions are kept as separate lines
    descriptions = unique_terms([d.get('dsDescriptionValue')
                                 for d in citation.get('dsDescription', [])])
    description = '<br>'.join(descriptions) or hit.get('description') or ''

    # Search results list authors when the published metadata does not
    authors = [a.get('authorName') for a in citation.get('author', [])]

    # Subjects, keywords, topics, kinds of data and CAFE terms
    keywords = [k.get('keywordValue') for k in citation.get('keyword', [])]
    topics = [t.get('topicClassValue') for t in citation.get('topicClassification', [])]
    terms = unique_terms(citation.get('subject'), keywords, topics, citation.get('kindOfData'),
                         get_block_fields(version, 'AdditionalMetadataAboutDataset')
                         .get('cafeDatasetTerms'))

    # Grant agencies and numbers, in the format used for NCI award matching
    funding = [{'funder': {'name': g.get('grantNumberAgency')},
                'award': {'number': g.get('grantNumberValue')}}
               for g in citation.get('grantNumber', [])]

    # The dataset's own DOI link, then publication links, then links in other
    # related material fields
    links, pmids, dois = get_publication_refs(citation.get('publication', []), source_id)
    links = [format_doi_url(source_id), *links]
    for text in unique_terms(citation.get('alternativeURL'), citation.get('relatedMaterial'),
                             citation.get('relatedDatasets'), citation.get('dataSources')):
        links.extend(map(trim_citation, URL_PATTERN.findall(html.unescape(text))))
        if text.lower().startswith('doi:') and (doi := normalize_doi(text)):
            links.append(format_doi_url(doi))

    # Study design and assay fields of the biomedical and social science blocks
    study = unique_terms(bio.get('studyDesignType'), bio.get('studyOtherDesignType'),
                         get_block_fields(version, 'socialscience').get('timeMethod'))
    assays = unique_terms(bio.get('studyAssayTechnologyType'),
                          bio.get('studyAssayOtherTechnologyType'),
                          bio.get('studyAssayMeasurementType'),
                          bio.get('studyAssayOtherMeasurmentType'))

    # License name, then terms of use and access as plain text
    limits = unique_terms((version.get('license') or {}).get('name'),
                          *[plain_text(version.get(k) or '') for k in
                            ('termsOfUse', 'termsOfAccess', 'restrictions', 'conditions',
                             'citationRequirements')])

    return {
        'type': 'dataset',
        'dataset_uuid': str(uuid.uuid5(UUID_NAMESPACE, 'Dataverse||' + identity)),
        'dataset_source_repo': 'Dataverse',
        'dataset_title': ' '.join(title.split()),
        'description': format_description(description, source_url),
        'dataset_source_id': source_id,
        'dataset_source_url': source_url,
        'PI_name': ';'.join(unique_terms(authors) or unique_terms(hit.get('authors'))),
        'dataset_pmid': pmids,
        'funding_source': ';'.join(get_nci_core_projects(funding)),
        'release_date': format_release_date(version),
        'limitations_for_reuse': ';'.join(limits),
        'assay_method': ';'.join(assays),
        'study_type': ';'.join(study),
        'primary_disease': 'Not Reported',
        'study_links': ';'.join(link.replace(';', '%3B') for link in unique_terms(links)),
        'related_terms': ';'.join(t for t in terms if t.casefold() not in EXCLUDED_TERMS),
        'entity_id': hit['entity_id'],
        'version_id': hit['versionId'],
        'collection': hit['identifier_of_dataverse'],
        'publication_dois_to_resolve': dois,
    }



def get_pmids_for_dois(session, dois:list, mapping_path:str):
    """Map publication DOIs to PubMed IDs with NCBI E-utilities.

    A PMID is kept only when the DOI matches exactly one PubMed record and that
    record's article IDs list the same DOI. DOI searches are tokenized, so a
    single search match alone can be a different article. Results are saved as
    a checkpoint and only DOIs missing from an existing checkpoint are searched
    again.

    Args:
        session (requests.Session): Session used for E-utilities requests
        dois (list): Lowercase publication DOIs to resolve
        mapping_path (str): Path of the checkpoint CSV with columns doi, pmid,
            pubmed_matches

    Returns:
        dict: DOI to PMID. Completed lookups without a verified match map to
            ''. Failed lookups are omitted and retried on the next run.
    """

    auth = {'tool': 'INS-Data', 'email': os.environ.get('NCBI_EMAIL', ''),
            'api_key': os.environ.get('NCBI_API_KEY', '')}
    auth = {k: v for k, v in auth.items() if v}
    if 'api_key' not in auth:
        print("Warning: No NCBI_API_KEY found. Searches will be slower.")
    delay = 0.11 if 'api_key' in auth else 0.34  # NCBI: 10 or 3 requests/second

    # Load checkpoint of previously searched DOIs
    mapping = {}
    if os.path.exists(mapping_path):
        checkpoint = pd.read_csv(mapping_path, dtype=str, keep_default_na=False)
        mapping = dict(zip(checkpoint['doi'],
                           zip(checkpoint['pmid'], checkpoint['pubmed_matches'])))
        print(f"Loaded {len(mapping)} DOI-PMID mappings from {mapping_path}")

    # Search only unresolved DOIs. Keep candidates with exactly one match
    dois_to_search = [doi for doi in dict.fromkeys(dois) if doi not in mapping]
    candidates = {}
    failed = []
    for doi in tqdm(dois_to_search, desc="Finding PMIDs for DOIs", ncols=80):
        try:
            pmids = get_json(session, f"{EUTILS_API}/esearch.fcgi", db='pubmed',
                             term=f"{doi}[doi]", retmode='json',
                             **auth)['esearchresult']['idlist']
        except Exception as exc:
            tqdm.write(f"Warning: PubMed search failed for {doi}: {exc}")
            failed.append(doi)
            continue
        if len(pmids) == 1:
            candidates[doi] = pmids[0]
        else:
            mapping[doi] = ('', str(len(pmids)))
        time.sleep(delay)

    # Verify that each candidate's article IDs list the searched DOI
    pmids = list(dict.fromkeys(candidates.values()))
    for start in range(0, len(pmids), 200):
        batch = pmids[start:start + 200]
        try:
            result = get_json(session, f"{EUTILS_API}/esummary.fcgi", db='pubmed',
                              id=','.join(batch), retmode='json', **auth)['result']
        except Exception as exc:
            tqdm.write(f"Warning: PubMed summary failed for {len(batch)} PMIDs: {exc}")
            failed.extend(doi for doi, pmid in candidates.items() if pmid in batch)
            continue
        for doi, pmid in candidates.items():
            if pmid not in batch:
                continue
            summary = result.get(pmid)
            if (not isinstance(summary, dict) or 'error' in summary
                    or not isinstance(summary.get('articleids'), list)):
                tqdm.write(f"Warning: PubMed summary unavailable for PMID {pmid} ({doi}).")
                failed.append(doi)
                continue
            verified = any(i.get('idtype') == 'doi' and i.get('value', '').lower() == doi
                           for i in summary['articleids'])
            mapping[doi] = (pmid if verified else '', '1')
        time.sleep(delay)

    if dois_to_search:
        os.makedirs(os.path.dirname(mapping_path), exist_ok=True)
        pd.DataFrame([(doi, pmid, matches) for doi, (pmid, matches) in mapping.items()],
                     columns=['doi', 'pmid', 'pubmed_matches']
                     ).to_csv(mapping_path, index=False)

    if failed:
        print(f"WARNING: PubMed lookup failed for {len(failed)} DOIs. They will "
              f"be searched again on the next run.")

    unique_dois = set(dois)
    resolved = {doi: pmid for doi, (pmid, _) in mapping.items()
                if doi in unique_dois}
    print(f"PMIDs found for {sum(bool(p) for p in resolved.values())} of "
          f"{len(unique_dois)} related publication DOIs.")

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

    print(f"---\nLinking Dataverse datasets with NCI DOCs via programs and projects...")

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
        docs.append(';'.join(sorted({d.strip() for d in doc_values if d.strip()})))

    print(f"Done! NCI DOCs mapped to Dataverse datasets.\n"
          f"Datasets with a mapped DOC:     {sum(bool(d) for d in docs)}")

    return program_ids, docs



def build_dataverse_dataframe(records:list, pmid_map:dict, program_ids:list, docs:list):
    """Add PubMed IDs, programs and DOCs to mapped Dataverse records.

    Args:
        records (list): Rows from map_dataverse_record
        pmid_map (dict): Lowercase publication DOI to PMID
        program_ids (list): Program IDs, one per record
        docs (list): DOCs, one per record

    Returns:
        pd.DataFrame: One row per dataset with DATASET_COLUMNS + EXTRA_COLUMNS
    """

    rows = []
    for record, program_id, doc in zip(records, program_ids, docs):
        dois = record['publication_dois_to_resolve']
        rows.append({
            **record,
            'dataset_doc': doc,
            'dataset_pmid': ';'.join(unique_terms(record['dataset_pmid'],
                                                  [pmid_map.get(doi) for doi in dois])),
            'publication_dois_to_resolve': ';'.join(dois),
            'program_id': program_id,
        })

    return pd.DataFrame(rows, columns=DATASET_COLUMNS + EXTRA_COLUMNS).fillna('')



def gather_dataverse_data():
    """Main function for the Dataverse data gathering workflow. Uses the
    Dataverse Search and Native APIs to find datasets for the search defined
    in config.py, then maps them to the INS dataset data model.

    Input and output filepaths are handled in config.py. Saved search,
    published metadata and PubMed results are reused on reruns.

    Returns:
        pd.DataFrame: Processed Dataverse dataset metadata
    """

    print(f"\n---\nDATASETS - DATAVERSE:\n"
          f"Gathering, formatting, and saving Dataverse data...\n---\n")

    # Define paths from config
    raw_json_path = config.DATAVERSE_RAW_JSON_PATH
    versions_dir = config.DATAVERSE_VERSIONS_DIR
    pmid_mapping_path = config.DATAVERSE_PMID_MAPPING_PATH
    output_csv = config.DATAVERSE_INTERMED_CSV

    # Create directories if they don't exist
    for path in [raw_json_path, pmid_mapping_path, output_csv]:
        os.makedirs(os.path.dirname(path), exist_ok=True)

    with build_dataverse_session() as session:

        # Load or create raw Dataverse search results intermediate
        print(f"Searching Dataverse for {config.DATAVERSE_SEARCH_PARAMS['q']} records of "
              f"type '{config.DATAVERSE_SEARCH_PARAMS['type']}' with filter "
              f"{config.DATAVERSE_SEARCH_PARAMS['fq']}...")
        hits = get_dataverse_search_records(session, raw_json_path)
        print(f"Dataverse records loaded: {len(hits)}")

        # Load or request published metadata and check it matches the search
        print(f"---\nLoading and validating published Dataverse metadata...")
        versions = {hit['entity_id']: get_published_version(session, versions_dir, hit)
                    for hit in tqdm(hits, desc="Loading published metadata", ncols=80)}

        # Map to INS data model
        print(f"---\nCleaning and formatting Dataverse datasets...")
        records = [map_dataverse_record(hit, versions[hit['entity_id']]) for hit in hits]
        print(f"Formatted {len(records)} Dataverse datasets.")

        # Find PMIDs of related publications
        print(f"---\nMapping related publication DOIs to PubMed IDs...")
        publication_dois = [doi for r in records for doi in r['publication_dois_to_resolve']]
        pmid_map = get_pmids_for_dois(session, publication_dois, pmid_mapping_path)

    # Pull DOC from projects and programs
    core_projects_list = [r['funding_source'].split(';') if r['funding_source'] else []
                          for r in records]
    program_ids, docs = get_docs_for_projects(core_projects_list)

    # Add PMIDs and DOCs
    df = build_dataverse_dataframe(records, pmid_map, program_ids, docs)

    # Save results. Write a temporary file first so a partial CSV is never reused
    tmp_csv = output_csv + '.tmp'
    df.to_csv(tmp_csv, index=False, encoding='utf-8')
    os.replace(tmp_csv, output_csv)

    print(f"\n\nSuccess! Dataverse datasets saved to {output_csv}.\n"
          f"Total Dataverse dataset records:    {len(df)}\n"
          f"With an NCI award number:           {(df['funding_source'] != '').sum()}\n"
          f"Placeholder descriptions:           {(df['description'] == NO_DESCRIPTION).sum()}\n")

    return df



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    # Run main workflow
    gather_dataverse_data()
