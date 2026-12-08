"""
gather_zenodo_data.py
2026-12-08 ZD

This module defines primary function gather_zenodo_data that gathers metadata
for datasets in the Zenodo repository (https://zenodo.org/) using the Zenodo
Records API. No input file is required. The search is defined by default
parameters in config.py: records with resource type Dataset that match the
exact phrase "National Cancer Institute".

The workflow follows these steps:
1. Page through the Zenodo Records API and save the raw JSON results
2. Exclude missing titles, confidently non-English metadata, and
   record IDs listed in config.CUSTOM_EXCLUSIONS
3. Resolve related publication DOIs to PubMed IDs using NCBI's E-utilities
4. Link NCI core projects and DOCs using the project and program intermediates
5. Map Zenodo fields to the INS dataset data model and save zenodo_datasets.csv

The intermediate zenodo_datasets.csv is finalized with `package_output_data.py`
into a TSV ready for loading within INS. Intermediate files are saved at each
step and reused if they already exist.

Note: The Zenodo API is open and does not require an API key. An optional
ZENODO_API_TOKEN in .env allows larger pages. Records are requested in the
native InvenioRDM JSON format, which has structured names, ROR identifiers,
licenses and awards that the documented legacy JSON format lacks.
"""

import html
import json
import os
import re
import time
import uuid
from datetime import datetime

import nh3
import pandas as pd
import requests
from langdetect import DetectorFactory, detect_langs
from langdetect.lang_detect_exception import LangDetectException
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

# Native InvenioRDM serialization of Zenodo records
ZENODO_ACCEPT = 'application/vnd.inveniordm.v1+json'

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
    'program_id', 'record_doi', 'concept_record_id', 'access_status',
    'communities', 'publication_dois', 'nci_funded', 'nci_affiliated',
    'funders_raw',
]

# Language detection must give the same result when a snapshot is reprocessed.
DetectorFactory.seed = 0

# Placeholder for records without a description
NO_DESCRIPTION = "No description for this dataset was provided within source: Zenodo"

# Recorded when a configured custom exclusion has no reason
CUSTOM_EXCLUSION_REASON = 'custom_exclusion'

# Rich text kept in descriptions. Other tags are removed but their text is kept
DESCRIPTION_TAGS = {
    'a', 'b', 'blockquote', 'br', 'code', 'div', 'em', 'h1', 'h2', 'h3', 'h4',
    'h5', 'h6', 'hr', 'i', 'li', 'ol', 'p', 'pre', 'strong', 'sub', 'sup',
    'table', 'tbody', 'td', 'th', 'thead', 'tr', 'u', 'ul',
}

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

# Relations where the related work describes or publishes this dataset. Used
# to order study links and to find PubMed IDs
PUBLICATION_RELATIONS = {
    'issupplementto', 'ispublishedin', 'isdescribedby', 'isdocumentedby',
    'iscitedby', 'isreferencedby',
}

# Relations to other versions of the same Zenodo record. Not study links
VERSION_RELATIONS = {
    'isnewversionof', 'ispreviousversionof', 'isversionof', 'hasversion',
}

DOI_PATTERN = re.compile(r'^10\.\d{4,9}/\S+$')
PUBMED_URL_PATTERN = re.compile(
    r'(?:pubmed\.ncbi\.nlm\.nih\.gov/|ncbi\.nlm\.nih\.gov/pubmed/)(\d+)')



def get_api_token():
    """Return the optional Zenodo personal access token from .env, or ''."""

    return os.environ.get('ZENODO_API_TOKEN', '').strip()



def build_zenodo_session(token:str=''):
    """Create a requests session with Zenodo headers. The token, if any, is
    sent only in the Authorization header and never printed."""

    session = requests.Session()
    session.headers.update({'Accept': ZENODO_ACCEPT,
                            'User-Agent': config.ZENODO_USER_AGENT})
    if token:
        session.headers['Authorization'] = f"Bearer {token}"

    return session



def wait_for_rate_limit(headers):
    """Sleep until the rate limit window resets when no requests remain."""

    remaining = str(headers.get('X-RateLimit-Remaining', ''))
    reset = str(headers.get('X-RateLimit-Reset', ''))
    if remaining == '0' and reset.isdigit():
        wait = min(max(int(reset) - time.time(), 0) + 1, 65)
        tqdm.write(f"Zenodo rate limit reached. Waiting {wait:.0f}s...")
        time.sleep(wait)



def get_zenodo_page(session, url:str, params:dict=None):
    """Request one page of Zenodo API results as JSON with retries on transient
    network errors, rate limiting (429) and server errors (5xx).

    Args:
        session (requests.Session): Session with Zenodo headers
        url (str): Zenodo API URL
        params (dict, optional): Query parameters. Not needed when the url is
            a complete link provided by the API.

    Returns:
        dict: JSON response

    Raises:
        RuntimeError: If the request fails or the response is not JSON.
    """

    max_retries = 5
    for attempt in range(max_retries):
        wait = 2 ** attempt * 2
        try:
            response = session.get(url, params=params, timeout=60)
        except (requests.exceptions.ConnectionError,
                requests.exceptions.Timeout) as exc:
            error = exc.__class__.__name__
        else:
            if response.status_code == 429 or response.status_code >= 500:
                error = f"HTTP {response.status_code}"
                retry_after = str(response.headers.get('Retry-After', ''))
                if retry_after.isdigit():
                    wait = min(int(retry_after), 120)
            elif response.status_code >= 400:
                # Zenodo explains invalid requests, e.g. page size or token issues
                raise RuntimeError(f"Zenodo API request failed (HTTP "
                                   f"{response.status_code}): {response.text[:300]}")
            else:
                wait_for_rate_limit(response.headers)
                try:
                    return response.json()
                except ValueError as exc:
                    raise RuntimeError(f"Zenodo API returned a non-JSON "
                                       f"response for {response.url}") from exc

        if attempt < max_retries - 1:
            tqdm.write(f"Warning: Zenodo request failed ({error}) on attempt "
                       f"{attempt + 1}/{max_retries}, retrying in {wait}s...")
            time.sleep(wait)

    raise RuntimeError(f"Zenodo API request failed after {max_retries} "
                       f"attempts ({error}): {url}")



def get_zenodo_search_records(session, query:str, resource_type:str,
                              sort:str, per_page:int):
    """Page through Zenodo search results and return all records.

    Args:
        session (requests.Session): Session with Zenodo headers
        query (str): Search query, e.g. '"National Cancer Institute"'
        resource_type (str): Resource type filter, e.g. 'dataset'
        sort (str): Sort order of results
        per_page (int): Records per page (25 anonymous, 100 with a token)

    Returns:
        list: Raw record dictionaries, deduplicated by record id
    """

    url = config.ZENODO_API_URL
    params = {'q': query, 'type': resource_type, 'sort': sort,
              'size': per_page, 'page': 1}

    records = []
    total = None

    with tqdm(desc="Fetching Zenodo pages", ncols=80) as pbar:
        while url:
            page = get_zenodo_page(session, url, params)
            hits = page.get('hits', {})
            total = hits.get('total', total)
            records.extend(hits.get('hits', []))
            pbar.update(1)

            # Next link is absolute and already includes all query parameters
            url = page.get('links', {}).get('next')
            params = None

            # Be polite to the API between pages
            if url:
                time.sleep(1)

    # Records published during paging can shift results. Keep the first of each
    seen = set()
    unique_records = []
    for record in records:
        record_id = str(record.get('id'))
        if record_id not in seen:
            seen.add(record_id)
            unique_records.append(record)
    if len(unique_records) < len(records):
        print(f"Removed {len(records) - len(unique_records)} duplicate records "
              f"returned across pages.")

    if total is not None and len(unique_records) != total:
        print(f"WARNING: Zenodo reported {total} total results but "
              f"{len(unique_records)} unique records were collected. Rerun "
              f"with overwrite_intermeds=True if results changed while paging.")

    return unique_records



def save_json(path:str, data):
    """Write JSON to a temporary file first so an interrupted run never leaves
    a partial checkpoint that later runs would reuse."""

    tmp_path = path + '.tmp'
    with open(tmp_path, 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
    os.replace(tmp_path, path)



def clean_newlines(text):
    """Replace newline-type characters in a string with a single space."""

    if not isinstance(text, str):
        return text
    return re.sub(r'\s*[\r\n\u2028\u2029]+\s*', ' ', text).strip()



def unique(values):
    """Distinct non-blank values in order of appearance."""

    return list(dict.fromkeys(v for v in values if v))



def normalize_doi(identifier:str):
    """Return a bare DOI from a DOI, 'doi:' identifier or doi.org URL, or ''."""

    doi = re.sub(r'\s+', '', identifier or '').rstrip('.,')
    doi = re.sub(r'^(?:https?://(?:dx\.)?doi\.org/|doi:)', '', doi,
                 flags=re.IGNORECASE)
    return doi if DOI_PATTERN.match(doi) else ''



def get_record_doi(record:dict):
    """DOI of a Zenodo record. Zenodo mints 10.5281/zenodo.* DOIs; others are
    registered externally, e.g. Dryad DOIs for records in the Dryad community."""

    return ((record.get('pids') or {}).get('doi') or {}).get('identifier') or ''



def get_community_slugs(record:dict):
    """Short names of the Zenodo communities that include a record."""

    communities = (record.get('parent') or {}).get('communities') or {}
    return unique(entry.get('slug') for entry in communities.get('entries') or [])



def get_dryad_link(record:dict):
    """Dryad landing page for records in the Zenodo 'dryad' community, which
    mirrors Dryad datasets under their Dryad DOI. Blank for other records."""

    doi = get_record_doi(record)
    if 'dryad' not in get_community_slugs(record) or not doi \
            or doi.lower().startswith('10.5281/'):
        return ''
    return f"https://datadryad.org/dataset/doi:{doi}"



def format_creator_names(creators:list):
    """Join creator names as 'First Last' in creator order, separated by ';'.
    Organization names are kept as-is."""

    names = []
    for creator in creators or []:
        person = creator.get('person_or_org') or {}
        given = (person.get('given_name') or '').strip()
        family = (person.get('family_name') or '').strip()
        # Zenodo stores personal names as 'Family, Given' when both are known
        name = f"{given} {family}" if given and family else person.get('name') or ''
        # Semicolons delimit list-like values in INS
        name = clean_newlines(name).replace(';', ',').strip(' ,')
        if name:
            names.append(name)

    return ';'.join(unique(names))



def plain_text(markup:str):
    """Visible text of an HTML fragment."""

    clean = nh3.clean(markup or '', clean_content_tags={'iframe', 'script', 'style'})
    return html.unescape(re.sub(r'<[^>]+>', ' ', clean)).strip()



def is_non_english(title:str, description:str):
    """Conservatively detect non-English metadata locally.

    Require at least 50 letters and a combined non-English score of 0.9.
    Retain short/uncertain text or evidence of English in either field. The
    detector need not identify the exact foreign language (e.g. Uzbek is not
    supported), so scores across non-English languages are added together.
    """

    def language_scores(text):
        text = re.sub(r'https?://\S+|\S+@\S+', ' ', text, flags=re.IGNORECASE)
        if sum(char.isalpha() for char in text) < 50:
            return {}
        return {result.lang: result.prob for result in detect_langs(text.lower())}

    try:
        scores = language_scores(title + '\n' + description)
        if sum(prob for lang, prob in scores.items() if lang != 'en') < 0.9:
            return False
        return not any(language_scores(text).get('en', 0) >= 0.1
                       for text in (title, description))
    except LangDetectException as exc:
        print(f"Warning: Zenodo language detection failed for {title!r}: "
              f"{exc}. Keeping this record for review.")
        return False



def filter_zenodo_records(records:list, custom_exclusions:dict=None):
    """Remove unusable metadata, returning retained records and an audit table.

    The raw snapshot is never modified. Missing descriptions are not excluded;
    they get the NO_DESCRIPTION placeholder. The optional NCI relevance filter
    is separate from these title and language checks.

    custom_exclusions maps Zenodo record IDs to optional reasons. Built-in
    checks run first, so their reason is kept when a configured record is
    already excluded. Configured IDs that are not in the records are ignored.
    """

    custom_exclusions = {
        str(record_id).strip(): str(reason or '').strip() or CUSTOM_EXCLUSION_REASON
        for record_id, reason in (custom_exclusions or {}).items()}
    retained, excluded, already_excluded = [], [], []
    for record in records:
        record_id = str(record.get('id') or '')
        metadata = record.get('metadata') or {}
        title = plain_text(metadata.get('title'))
        description = plain_text(metadata.get('description'))
        if not title:
            reason = 'missing_title'
        elif is_non_english(title, description):
            reason = 'non_english'
        else:
            reason = ''
        if reason and record_id in custom_exclusions:
            already_excluded.append(f"{record_id} ({reason})")
        reason = reason or custom_exclusions.get(record_id, '')
        if reason:
            excluded.append({
                'dataset_source_id': record_id,
                'dataset_title': clean_newlines(title),
                'reason': reason,
            })
        else:
            retained.append(record)

    missing_ids = sorted(set(custom_exclusions)
                         - {str(record.get('id') or '') for record in records})
    if missing_ids:
        print(f"Note: Custom Zenodo exclusion IDs not found in the search "
              f"results: {', '.join(missing_ids)}")
    if already_excluded:
        print(f"Note: Custom Zenodo exclusion IDs already excluded by another "
              f"check: {', '.join(already_excluded)}")

    return retained, pd.DataFrame(excluded, columns=[
        'dataset_source_id', 'dataset_title', 'reason'])



def format_release_date(publication_date:str):
    """Format complete ISO publication dates as MM/DD/YYYY.

    Year-only and year-month dates are left blank instead of guessing the
    missing month or day."""

    value = (publication_date or '').strip()
    if not value:
        return ''
    date_format = {4: '%Y', 7: '%Y-%m', 10: '%Y-%m-%d'}.get(len(value))
    if not date_format:
        raise ValueError(f"Invalid Zenodo publication date: {value!r}")
    try:
        date = datetime.strptime(value, date_format)
    except ValueError as exc:
        raise ValueError(f"Invalid Zenodo publication date: {value!r}") from exc

    return date.strftime('%m/%d/%Y') if date_format == '%Y-%m-%d' else ''



def format_description(description:str, base_url:str):
    """Sanitize a Zenodo HTML description and keep its rich text.

    Packaging reduces descriptions to ASCII and converts double quotes to
    apostrophes, but keeps HTML entities in descriptions. Non-ASCII characters
    and literal apostrophes are encoded as HTML references so they survive.
    Records without a description get the NO_DESCRIPTION placeholder.
    """

    clean = nh3.clean(description or '', tags=DESCRIPTION_TAGS,
                      attributes={'a': {'href'}, 'td': {'colspan', 'rowspan'},
                                  'th': {'colspan', 'rowspan'}},
                      clean_content_tags={'iframe', 'script', 'style'},
                      url_schemes={'http', 'https', 'mailto'},
                      url_relative=('rewrite_with_base', base_url))
    clean = clean_newlines(clean)
    if not plain_text(clean):
        return NO_DESCRIPTION

    return (clean.replace("'", '&#39;')
            .encode('ascii', 'xmlcharrefreplace').decode())



def format_limitations(record:dict):
    """Access restrictions and licenses of a record, separated by ';'."""

    access = record.get('access') or {}
    status = access.get('status') or ''
    limitations = []
    if status == 'restricted':
        limitations.append('Restricted file access')
    elif status == 'embargoed':
        until = (access.get('embargo') or {}).get('until')
        limitations.append(f"Embargoed file access until {until}" if until
                           else 'Embargoed file access')
    elif status == 'metadata-only':
        limitations.append('Metadata-only record without files')

    for right in (record.get('metadata') or {}).get('rights') or []:
        title = (right.get('title') or {}).get('en') or right.get('id') or ''
        limitations.append(clean_newlines(title).replace(';', ','))

    return ';'.join(unique(limitations))



def format_related_terms(subjects:list):
    """Join unique subjects and keywords, separated by ';'. Values that contain
    semicolons are split to avoid breaking the list-like format."""

    terms = []
    for subject in subjects or []:
        for term in str(subject.get('subject') or '').split(';'):
            terms.append(clean_newlines(term))

    return ';'.join(unique(terms))



def normalize_related_link(identifier:str, scheme:str):
    """Convert a Zenodo related identifier to a URL. DOIs are resolved through
    doi.org. Identifiers that cannot be linked, e.g. bare accessions, return
    None."""

    identifier = re.sub(r'\s+', '', identifier or '').rstrip('.,')
    scheme = (scheme or '').lower()
    doi = normalize_doi(identifier)
    if doi:
        return 'https://doi.org/' + doi
    if re.match(r'^https?://', identifier, flags=re.IGNORECASE):
        return identifier
    if scheme == 'pmid' and identifier.isdigit():
        return f"https://pubmed.ncbi.nlm.nih.gov/{identifier}/"
    if scheme == 'arxiv' and identifier:
        return 'https://arxiv.org/abs/' + re.sub(r'^arxiv:', '', identifier,
                                                  flags=re.IGNORECASE)
    return None



def get_relation(related:dict):
    """Relation type id of a related identifier, e.g. 'issupplementto'."""

    return ((related.get('relation_type') or {}).get('id') or '').lower()



def get_study_links(record:dict):
    """Link the Dryad landing page, record/concept DOIs and related works.

    Include alternate identifier and publication DOIs before their temporary
    fields are dropped by packaging. Version-lineage relations are skipped.
    """

    metadata = record.get('metadata') or {}
    parent_pids = (record.get('parent') or {}).get('pids') or {}
    concept_doi = (parent_pids.get('doi') or {}).get('identifier')
    links = [get_dryad_link(record),
             normalize_related_link(get_record_doi(record), 'doi'),
             normalize_related_link(concept_doi, 'doi')]
    related_ids = [r for r in metadata.get('related_identifiers') or []
                   if get_relation(r) not in VERSION_RELATIONS]
    # Stable sort places publications first
    related_ids.sort(key=lambda r: get_relation(r) not in PUBLICATION_RELATIONS)
    links.extend(normalize_related_link(r.get('identifier'), r.get('scheme'))
                 for r in related_ids)
    links.extend(normalize_related_link(doi, 'doi')
                 for doi in get_publication_ids(record)[0])
    links.extend(normalize_related_link(r.get('identifier'), 'doi')
                 for r in metadata.get('identifiers') or []
                 if normalize_doi(r.get('identifier')))

    seen, distinct = set(), []
    for link in unique(links):
        doi = normalize_doi(link)
        key = doi.casefold() if doi else link
        if key not in seen:
            seen.add(key)
            distinct.append(link.replace(';', '%3B'))
    return ';'.join(distinct)



def get_publication_ids(record:dict):
    """Find DOIs and PubMed IDs of publications related to a record.

    Related identifiers with a publication relation (PUBLICATION_RELATIONS)
    are used unless they are typed as a non-publication, e.g. a dataset. A
    record DOI registered outside Zenodo and Dryad is also used because
    depositors sometimes reuse the article DOI. DOIs that are not in PubMed
    are dropped later by the PMID search.

    Returns:
        tuple: Two lists, publication DOIs and PubMed IDs
    """

    dois, pmids = [], []
    for related in (record.get('metadata') or {}).get('related_identifiers') or []:
        if get_relation(related) not in PUBLICATION_RELATIONS:
            continue
        resource_type = (related.get('resource_type') or {}).get('id') or ''
        if resource_type and resource_type != 'other' \
                and not resource_type.startswith('publication'):
            continue
        identifier = (related.get('identifier') or '').strip()
        scheme = (related.get('scheme') or '').lower()
        pubmed_url = PUBMED_URL_PATTERN.search(identifier)
        if scheme == 'pmid':
            pmids.append(re.sub(r'\D', '', identifier))
        elif pubmed_url:
            pmids.append(pubmed_url.group(1))
        else:
            dois.append(normalize_doi(identifier))

    record_doi = get_record_doi(record)
    if not record_doi.lower().startswith('10.5281/') and not get_dryad_link(record):
        dois.append(normalize_doi(record_doi))

    # Zenodo DOIs belong to other Zenodo records, which are not in PubMed
    dois = [d for d in dois if not d.lower().startswith('10.5281/')]

    return unique(dois), unique(pmids)



def is_nci_name(name:str):
    """True if an organization name refers to the US National Cancer Institute.
    Affiliations can list several institutions, so each part is checked."""

    for part in re.split(r';|\bAND\b|#', name or ''):
        if 'national cancer institute' in part.lower() \
                and not NON_US_NCI_PATTERN.search(part):
            return True
    return False



def is_nci_funder(funder:dict):
    """True if a Zenodo funder is the National Cancer Institute, matched by
    ROR or name."""

    return (funder.get('id') == config.ZENODO_NCI_ROR
            or is_nci_name(funder.get('name')))



def get_nci_core_projects(funding:list):
    """Extract normalized NCI core project IDs from Zenodo award numbers.

    Depositors enter award numbers as free text, e.g. '5R01CA237037-05' or
    'P50 CA254865-01'. These are normalized to the core project format used in
    INS (activity code + institute code + 6 digit serial, e.g. R01CA237037).
    Extramural awards are kept when the institute code is CA, whichever funder
    was entered. Intramural awards are kept when the funder is NCI. These are
    the same rules used for Dryad datasets.

    Args:
        funding (list): Zenodo funding dictionaries for one record

    Returns:
        list: Unique core project IDs in order of appearance
    """

    projects = []
    for entry in funding or []:
        nci = is_nci_funder(entry.get('funder') or {})
        award_number = (entry.get('award') or {}).get('number') or ''
        for match in AWARD_PATTERN.finditer(award_number):
            activity, institute, serial = match.groups()
            intramural = activity.startswith('ZI')
            if (intramural and nci) or (not intramural and institute == NCI_INSTITUTE_CODE):
                projects.append(activity + institute + serial.zfill(6))

    return unique(projects)



def format_funders_raw(funding:list):
    """Summarize funder names and original award numbers for troubleshooting."""

    entries = []
    for entry in funding or []:
        funder = ((entry.get('funder') or {}).get('name') or '').strip()
        award = ((entry.get('award') or {}).get('number') or '').strip()
        entries.append(f"{funder}: {award}" if award else funder)

    return ' | '.join(entries)



def is_nci_funded(funding:list, core_projects:list):
    """True if a record has an NCI funder entry or an NCI core project."""

    return bool(core_projects) or any(is_nci_funder(entry.get('funder') or {})
                                      for entry in funding or [])



def is_nci_affiliated(creators:list):
    """True if any creator is affiliated with the US National Cancer Institute."""

    return any(affiliation.get('id') == config.ZENODO_NCI_ROR
               or is_nci_name(affiliation.get('name'))
               for creator in creators or []
               for affiliation in creator.get('affiliations') or [])



def is_nci_related(record:dict):
    """True if a record is NCI-funded or has a creator affiliated with NCI."""

    metadata = record.get('metadata') or {}
    funding = metadata.get('funding')
    return (is_nci_funded(funding, get_nci_core_projects(funding))
            or is_nci_affiliated(metadata.get('creators')))



def get_pmid_for_doi(doi:str):
    """Search PubMed for article DOI and return list of matching PMIDs."""

    handle = Entrez.esearch(db='pubmed', term=f'"{doi}"[AID]', retmax=5)
    record = Entrez.read(handle)
    handle.close()

    return [str(pmid) for pmid in record['IdList']]



def get_pmids_for_dois(dois:list, mapping_path:str, overwrite_intermeds:bool=False):
    """Map publication DOIs to PubMed IDs with NCBI E-utilities.

    A PMID is kept only when the DOI matches exactly one PubMed record. Results
    are saved as a checkpoint and only DOIs missing from an existing checkpoint
    are searched again.

    Args:
        dois (list): Publication DOIs to resolve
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

    print(f"---\nLinking Zenodo datasets with NCI DOCs via programs and projects...")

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

    print(f"Done! NCI DOCs mapped to Zenodo datasets.\n"
          f"Datasets with a mapped DOC:     {sum(bool(d) for d in docs)}")

    return program_ids, docs



def build_zenodo_dataframe(records:list, pmid_map:dict=None,
                           program_ids:list=None, docs:list=None):
    """Map raw Zenodo records to the INS dataset data model.

    Args:
        records (list): Raw Zenodo records in InvenioRDM JSON format
        pmid_map (dict, optional): Publication DOI to PMID
        program_ids (list, optional): Program IDs, one per record
        docs (list, optional): DOCs, one per record

    Returns:
        pd.DataFrame: One row per dataset with DATASET_COLUMNS + EXTRA_COLUMNS
    """

    pmid_map = pmid_map or {}
    rows = []

    for i, record in enumerate(records):
        metadata = record.get('metadata') or {}
        record_id = str(record.get('id') or '')
        # The concept (parent) record id is shared by all versions of a record
        concept_id = str((record.get('parent') or {}).get('id') or record_id)
        source_url = ((record.get('links') or {}).get('self_html')
                      or f"https://zenodo.org/records/{record_id}")
        funding = metadata.get('funding') or []
        core_projects = get_nci_core_projects(funding)
        publication_dois, pmids = get_publication_ids(record)
        pmids = unique(pmids + [pmid_map.get(doi) for doi in publication_dois])

        rows.append({
            'type': 'zenodo_dataset',
            'dataset_uuid': str(uuid.uuid5(UUID_NAMESPACE,
                                           '||'.join(['Zenodo', concept_id]))),
            'dataset_source_repo': 'Zenodo',
            'dataset_title': clean_newlines(metadata.get('title') or ''),
            'description': format_description(metadata.get('description'),
                                              source_url),
            'dataset_source_id': record_id,
            'dataset_source_url': source_url,
            'PI_name': format_creator_names(metadata.get('creators')),
            'GPA': '',
            'dataset_doc': docs[i] if docs else '',
            'dataset_pmid': ';'.join(pmids),
            'funding_source': ';'.join(core_projects),
            'release_date': format_release_date(metadata.get('publication_date')),
            'limitations_for_reuse': format_limitations(record),
            'assay_method': '',
            'study_type': '',
            'primary_disease': 'Not Reported',
            'participant_count': '',
            'sample_count': '',
            'study_links': get_study_links(record),
            'related_genes': '',
            'related_diseases': '',
            'related_terms': format_related_terms(metadata.get('subjects')),
            'program_id': program_ids[i] if program_ids else '',
            'record_doi': get_record_doi(record),
            'concept_record_id': concept_id,
            'access_status': (record.get('access') or {}).get('status') or '',
            'communities': ';'.join(get_community_slugs(record)),
            'publication_dois': ';'.join(publication_dois),
            'nci_funded': is_nci_funded(funding, core_projects),
            'nci_affiliated': is_nci_affiliated(metadata.get('creators')),
            'funders_raw': clean_newlines(format_funders_raw(funding)),
        })

    return pd.DataFrame(rows, columns=DATASET_COLUMNS + EXTRA_COLUMNS)



def gather_zenodo_data(overwrite_intermeds:bool=False):
    """Main function for the Zenodo data gathering workflow. Uses the Zenodo
    Records API to find datasets for the search defined in config.py, then maps
    them to the INS dataset data model.

    Input and output filepaths are handled in config.py

    Args:
        overwrite_intermeds: Rerun all steps, even if intermediate files
            already exist (default False). False saves time and avoids
            unnecessary repeated API calls.

    Returns:
        pd.DataFrame: Processed Zenodo dataset metadata
    """

    print(f"\n---\nDATASETS - ZENODO:\n"
          f"Gathering, formatting, and saving Zenodo data...\n---\n")

    # Define paths from config
    raw_json_path = config.ZENODO_RAW_JSON_PATH
    pmid_mapping_path = config.ZENODO_PMID_MAPPING_PATH
    output_csv = config.ZENODO_INTERMED_CSV
    exclusions_csv = config.ZENODO_EXCLUSIONS_CSV

    # Create directories if they don't exist
    for path in [raw_json_path, pmid_mapping_path, output_csv, exclusions_csv]:
        os.makedirs(os.path.dirname(path), exist_ok=True)

    # Load or create raw Zenodo API results intermediate
    if os.path.exists(raw_json_path) and not overwrite_intermeds:
        print(f"Existing Zenodo API results loaded from {raw_json_path}")
        with open(raw_json_path, 'r', encoding='utf-8') as f:
            records = json.load(f)
    else:
        token = get_api_token()
        per_page = (config.ZENODO_PER_PAGE_WITH_TOKEN if token
                    else config.ZENODO_PER_PAGE)
        print(f"Searching Zenodo for {config.ZENODO_SEARCH_QUERY} records of "
              f"type '{config.ZENODO_RESOURCE_TYPE}' "
              f"({'authenticated' if token else 'anonymous'} requests, "
              f"{per_page} per page)...")
        with build_zenodo_session(token) as session:
            records = get_zenodo_search_records(session,
                                                config.ZENODO_SEARCH_QUERY,
                                                config.ZENODO_RESOURCE_TYPE,
                                                config.ZENODO_SORT, per_page)

        # Save raw results checkpoint
        print(f"Done! Saving raw Zenodo API results to {raw_json_path}")
        save_json(raw_json_path, records)

    print(f"Zenodo records loaded: {len(records)}")

    records, exclusions = filter_zenodo_records(records,
                                                config.CUSTOM_EXCLUSIONS)
    exclusions.to_csv(exclusions_csv, index=False, encoding='utf-8')
    print(f"Quality checks retained {len(records)} records and excluded "
          f"{len(exclusions)}. Exclusion reasons saved to {exclusions_csv}")
    for reason, count in exclusions['reason'].value_counts().items():
        print(f"    {reason}: {count}")

    # Optionally keep only NCI-funded or NCI-affiliated datasets
    if config.ZENODO_NCI_RELATED_ONLY:
        records = [r for r in records if is_nci_related(r)]
        print(f"Kept {len(records)} NCI-related Zenodo records.")

    # Find PMIDs of related publications
    print(f"---\nMapping related publication DOIs to PubMed IDs...")
    publication_dois = [doi for r in records for doi in get_publication_ids(r)[0]]
    pmid_map = get_pmids_for_dois(publication_dois, pmid_mapping_path,
                                  overwrite_intermeds)

    # Pull DOC from projects and programs
    core_projects_list = [get_nci_core_projects((r.get('metadata') or {}).get('funding'))
                          for r in records]
    program_ids, docs = get_docs_for_projects(core_projects_list)

    # Map to INS data model
    print(f"---\nCleaning and formatting Zenodo datasets...")
    df = build_zenodo_dataframe(records, pmid_map, program_ids, docs)

    # Save results
    df.to_csv(output_csv, index=False, encoding='utf-8')

    print(f"\n\nSuccess! Zenodo datasets saved to {output_csv}.\n"
          f"Total Zenodo dataset records:   {len(df)}\n"
          f"Also in the Dryad community:    {(df['study_links'].str.contains('datadryad.org')).sum()}\n"
          f"NCI-funded:                     {df['nci_funded'].sum()}\n"
          f"NCI-affiliated creators:        {df['nci_affiliated'].sum()}\n"
          f"Placeholder descriptions:       {(df['description'] == NO_DESCRIPTION).sum()}\n")

    return df



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    # Run main workflow
    gather_zenodo_data(overwrite_intermeds=False)
