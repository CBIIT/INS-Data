"""Gather visible TCIA Collections and Analysis Results for INS.

Run independently of the Qualtrics pipeline: python -m modules.gather_tcia_data
"""

import html
import json
import os
import re
import time
import uuid
from pathlib import Path
from urllib.parse import quote

import nh3
import pandas as pd
import requests
from dotenv import load_dotenv
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3.util.retry import Retry

import config


load_dotenv(Path(__file__).resolve().parents[1] / '.env')

TCIA_API = 'https://cancerimagingarchive.net/api/v2'
DATACITE_API = 'https://api.datacite.org/dois'
EUTILS_API = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
NAMESPACE = uuid.UUID('12345678-1234-5678-1234-567812345678')
# Endpoint, WordPress field prefix, INS study_type
CATALOGS = [('collections', 'collection_', 'Imaging Collection'),
            ('analysis-results', 'result_', 'Imaging Analysis Result')]
NIH_AWARD = re.compile(
    r'\b(?:\d?[A-Z][A-Z0-9]\d[ -]*[A-Z]{2}[ -]*\d{5,6}(?:-\d{2})?'
    r'|HHSN\d+[A-Z]?|75N\d+[A-Z0-9]+)\b')
# Type prefix, activity code, IC, serial and support-year suffix of an NIH award
NIH_CORE = re.compile(
    r'\d?([A-Z][A-Z0-9]\d)[ -]*([A-Z]{2})[ -]*(\d{5,6})(?:-\d{2}(?:[A-Z]\d)?)?')
DOI = re.compile(r'10\.\d{4,9}/[^\s"\'<>]+')
PUBMED_LINK = re.compile(r'(?:pubmed\.ncbi\.nlm\.nih\.gov/|ncbi\.nlm\.nih\.gov/pubmed/)(\d+)')
# Cancer type labels that qualify rather than name a disease
NON_DISEASE_TYPES = {'not applicable', 'non-cancer', 'metastatic disease', 'various'}
# Placeholder or catalog-wide values dropped from related_terms (case-insensitive)
NON_RELATED_TERMS = {'not applicable', 'various', 'community'}
# INS primary diseases and the TCIA names regrouped under them; keys map to themselves
DISEASE_GROUPS = {
    'Lung Cancer': ['Malignant Lung Neoplasm', 'Lung Non-Small Cell Carcinoma',
                    'Lung Adenocarcinoma', 'Lung Squamous Cell Carcinoma'],
    'Gliomas': ['Glioblastoma', 'Low Grade Glioma', 'Glioma', 'Diffuse Glioma',
                'Diffuse Midline Glioma'],
    'Head and Neck Cancer': ['Head and Neck Squamous Cell Carcinoma',
                             'Head and Neck Carcinomas', 'Nasopharyngeal Cancer',
                             'Oropharyngeal Cancer'],
    'Kidney Cancer': ['Kidney Renal Clear Cell Carcinoma',
                      'Kidney Renal Papillary Cell Carcinoma', 'Kidney Chromophobe',
                      'Renal Clear Cell Carcinoma'],
    'Colorectal Cancer': ['Colon Cancer', 'Colon Adenocarcinoma', 'Rectal Adenocarcinoma'],
    'Liver Cancer': ['Hepatocellular Carcinoma', 'Hepatoblastoma'],
    'Pancreatic Cancer': ['Pancreatic Adenocarcinoma', 'Pancreatic Ductal Adenocarcinoma',
                          'Pancreatic Neuroendocrine Tumor', 'Ductal Adenocarcinoma'],
    'Ovarian Cancer': ['Ovarian High Grade Serous Adenocarcinoma',
                       'Ovarian Serous Cystadenocarcinoma'],
    'Breast Cancer': ['Breast Invasive Carcinoma', 'HER2+ Breast Cancer'],
    'Leukemias': ['Acute Myeloid Leukemia', 'Leukemia'],
    'Lymphomas': ['Lymphoma', 'Hodgkin Lymphoma', 'Diffuse Large B-Cell Lymphoma'],
    'Soft Tissue Tumors and Sarcomas': ['Sarcoma', 'Soft Tissue Sarcoma',
                                        'Desmoid-Type Fibromatosis'],
    'Endometrial Cancer': ['Endometrial Carcinoma'],
    'Esophageal Cancer': ['Esophageal Carcinoma'],
    'Gastrointestinal Cancer': ['Stomach Adenocarcinoma', 'Gastroesophageal Cancer'],
    'Adrenal Gland Cancer': ['Adrenocortical Carcinoma'],
    'Meningiomas': ['Meningioma'],
    'Nerve Sheath Tumors': ['Vestibular Schwannoma'],
    'Melanomas': ['Melanoma', 'Cutaneous Melanoma'],
    'Healthy Patients': ['Healthy Subject'],
    'Non-Cancer': ['COVID-19 Infection', 'Lymphadenopathy'],
    'Multiple Cancer Types': ['Various'],
    # Kept as-is
    'Anal Cancer': [], 'Bladder Cancer': [], 'Brain Cancer': [], 'Cervical Cancer': [],
    'Clear Cell Carcinoma': [], 'Medulloblastoma': [], 'Metastatic disease': [],
    'Multiple Myeloma': [], 'Not Reported': [], 'Osteosarcoma': [], 'Prostate Cancer': [],
    'Skin Cancer': [], 'Squamous Cell Carcinoma': [], 'Thyroid Cancer': [],
    'Wilms Tumor': [],
}
DISEASE_MAP = {raw: ins for ins, raws in DISEASE_GROUPS.items() for raw in [ins, *raws]}
PRIMARY_DISEASE_OVERRIDES = {
    '10.7937/rrse-w278': 'Brain Cancer',
    '10.7937/3yat-e768': 'Brain Cancer',
}

# TCIA data types that describe how data were acquired, as INS assay methods
ASSAY_METHODS = {
    'CT': 'Computed Tomography (CT)',
    'MR': 'Magnetic Resonance Imaging (MRI)',
    'PT': 'Positron Emission Tomography (PET)',
    'NM': 'Nuclear Medicine',
    'US': 'Ultrasound',
    'MG': 'Mammography',
    'CR': 'Computed Radiography',
    'DX': 'Digital Radiography',
    'XA': 'X-Ray Angiography',
    'RF': 'Radiofluoroscopy',
    'RTIMAGE': 'Radiotherapy Imaging',
    'Whole Slide Image': 'Whole Slide Imaging',
    'Photomicrograph': 'Photomicrography',
    'Tissue Microarray': 'Tissue Microarray',
    'Immunofluorescence': 'Immunofluorescence',
    'Immunohistochemistry': 'Immunohistochemistry',
    'CODEX images': 'CODEX Multiplexed Imaging',
    'Single-cell Image': 'Single-Cell Imaging',
    'Multiphoton': 'Multiphoton Microscopy',
    'Multispectral Imaging': 'Multispectral Imaging',
    'Hyperspectral': 'Hyperspectral Imaging',
    'Capsule Endoscopy': 'Capsule Endoscopy',
}
# Clinical, documentation, annotation and derived types are not assay methods
NON_ASSAY_TYPES = {
    'Acquisition Metadata', 'Classification', 'Data Dictionary', 'Demographic',
    'Diagnosis', 'Exposure', 'Family History', 'Fiducial', 'Follow-Up', 'KO',
    'Measurement', 'Molecular Test', 'OT', 'Other', 'Pathology Detail', 'PR',
    'Protocol', 'Radiomic Feature', 'REG', 'RTDOSE', 'RTPLAN', 'RTSTRUCT', 'RWV',
    'SC', 'SEG', 'Segmentation', 'SR', 'Treatment',
}


def save_json(path, data):
    """Only make a snapshot visible to subsequent runs after a complete write."""
    tmp = path.with_suffix('.json.tmp')
    with tmp.open('w', encoding='utf-8') as f:
        json.dump(data, f, ensure_ascii=False, indent=2)
        f.write('\n')
    tmp.replace(path)


def get_json(session, url, **params):
    try:
        response = session.get(url, params=params, timeout=90)
        response.raise_for_status()
        return response.json()
    except requests.RequestException as exc:
        path = Path(config.TCIA_API_ERRORS)
        path.parent.mkdir(parents=True, exist_ok=True)
        logged = {k: v for k, v in params.items() if k != 'api_key'}
        error = re.sub(r'(api_key=)[^&\s]+', r'\1REDACTED', str(exc))
        pd.DataFrame([{'url': url, 'params': str(logged), 'error': error}]
                     ).to_csv(path, index=False)
        raise RuntimeError(f"Unable to read {url}; see {path}") from exc


def load_catalog(session, directory, endpoint):
    """Fetch every visible, full-text page or reuse this version's snapshot."""
    path = directory / f'tcia_{endpoint.replace("-", "_")}.json'
    if path.exists():
        snapshot = json.loads(path.read_text(encoding='utf-8'))
    else:
        records = []
        page = 1
        while True:
            data = get_json(session, f'{TCIA_API}/{endpoint}/',
                            page=page, per_page=100, v=1)
            if page == 1:
                total, pages = data['total'], data['total_pages']
            if (data['page'] != page or data['total'] != total
                    or data['total_pages'] != pages or data.get('include_hidden')
                    or not isinstance(data['results'], list) or not data['results']):
                raise ValueError(f'Unexpected TCIA {endpoint} pagination on page {page}')
            records.extend(data['results'])
            if page >= pages:
                break
            page += 1
        snapshot = {'total': total, 'results': records}

    if not snapshot['results'] or len(snapshot['results']) != snapshot['total']:
        raise ValueError(f'Incomplete TCIA {endpoint} snapshot: {path}')
    if any(r.get('hide_from_browse_table') == 'Yes' for r in snapshot['results']):
        raise ValueError(f'TCIA {endpoint} returned hidden datasets')
    if not path.exists():
        save_json(path, snapshot)
    return snapshot['results']


def load_datacite(session, directory, dois):
    """Cache source attributes by DOI; resume successful requests after an error."""
    path = directory / 'tcia_datacite.json'
    records = json.loads(path.read_text(encoding='utf-8')) if path.exists() else {}
    missing = [doi for doi in dois if doi not in records]
    if missing:
        try:
            for doi in tqdm(missing, desc='DataCite DOIs'):
                data = get_json(session, f'{DATACITE_API}/{quote(doi, safe="")}')
                attrs = data['data']['attributes']
                if attrs['doi'].casefold() != doi.casefold():
                    raise ValueError(f'DataCite DOI mismatch for {doi}')
                records[doi] = {k: attrs[k] for k in ('doi', 'creators', 'registered')}
        finally:
            save_json(path, records)
    return records


def load_pubmed(session, directory, dois):
    """Cache verified PMIDs by lowercase DOI (null if none); resume after an error."""
    path = directory / 'tcia_pubmed.json'
    records = json.loads(path.read_text(encoding='utf-8')) if path.exists() else {}
    missing = [doi for doi in dict.fromkeys(d.lower() for d in dois) if doi not in records]
    if not missing:
        return records
    auth = {'tool': 'INS-Data', 'email': os.environ.get('NCBI_EMAIL', ''),
            'api_key': os.environ.get('NCBI_API_KEY', '')}
    auth = {k: v for k, v in auth.items() if v}
    delay = 0.11 if 'api_key' in auth else 0.34  # NCBI: 10 or 3 requests/second
    try:
        candidates = {}
        for doi in tqdm(missing, desc='PubMed DOIs'):
            ids = get_json(session, f'{EUTILS_API}/esearch.fcgi', db='pubmed',
                           term=f'{doi}[doi]', retmode='json', **auth
                           )['esearchresult']['idlist']
            time.sleep(delay)
            if len(ids) == 1:
                candidates[doi] = ids[0]
            else:
                records[doi] = None
        # PubMed tokenizes DOI searches, so keep a match only if its record has the DOI.
        pmids = list(dict.fromkeys(candidates.values()))
        summaries = {}
        for start in range(0, len(pmids), 200):
            result = get_json(session, f'{EUTILS_API}/esummary.fcgi', db='pubmed',
                              id=','.join(pmids[start:start + 200]), retmode='json',
                              **auth)['result']
            summaries.update({pmid: result.get(pmid) or {} for pmid in result.get('uids', [])})
            time.sleep(delay)
        for doi, pmid in candidates.items():
            ids = summaries.get(pmid, {}).get('articleids') or []
            records[doi] = pmid if any(
                i.get('idtype') == 'doi' and i.get('value', '').lower() == doi
                for i in ids) else None
    finally:
        save_json(path, records)
    return records


def terms(*values):
    """Collect distinct source strings in order, ignoring WordPress false/nulls."""
    return list(dict.fromkeys(item.strip() for value in values
                              for item in (value if isinstance(value, list) else [value])
                              if isinstance(item, str) and item.strip()))


def plain_text(markup):
    return html.unescape(re.sub(r'<[^>]+>', ' ', markup)).strip()


def description(record, prefix):
    for field in ('summary', 'abstract'):
        source = record.get(prefix + field)
        if not source:
            continue
        # Keep rich text, but not embedded frames, executable markup or WP styles.
        clean = nh3.clean(source, tags={
            'a', 'b', 'br', 'div', 'em', 'h2', 'h3', 'h4', 'hr', 'i', 'li',
            'ol', 'p', 'strong', 'sub', 'sup', 'table', 'tbody', 'td', 'th',
            'thead', 'tr', 'u', 'ul',
        }, attributes={'a': {'href'}, 'td': {'colspan'}, 'th': {'colspan'}},
            clean_content_tags={'iframe', 'script', 'style'},
            url_schemes={'http', 'https', 'mailto'},
            url_relative=('rewrite_with_base', record['url']))
        if plain_text(clean):
            # Packaging converts double quotes to apostrophes and descriptions
            # to ASCII. Preserve literal apostrophes and scientific characters.
            return clean.replace("'", '&#39;').encode('ascii', 'xmlcharrefreplace').decode()
    raise ValueError(f"No TCIA summary or abstract for {record[prefix + 'doi']}")


def award_id(value):
    """Reduce NIH awards to core project numbers (e.g. P30CA068485); keep others."""
    value = ' '.join(value.split())
    match = NIH_CORE.fullmatch(value)
    return f'{match[1]}{match[2]}{int(match[3]):06d}' if match else value


def funding(record, prefix):
    awards = []
    table = record.get(prefix + 'funding') or ''
    for row in re.findall(r'<tr\b[^>]*>(.*?)</tr>', table, re.I | re.S):
        cells = [plain_text(cell) for cell in
                 re.findall(r'<t[dh]\b[^>]*>(.*?)</t[dh]>', row, re.I | re.S)]
        if cells and cells[0] == 'awardNumber':
            awards.extend(cells[1:])
    ack = plain_text(record.get(prefix + 'acknowledgements') or '')
    awards.extend(NIH_AWARD.findall(ack.replace('\xa0', ' ')))
    return ';'.join(terms([award_id(a) for a in awards if isinstance(a, str)]))


def assay_methods(record, downloads):
    """Map TCIA acquisition data types; fail on types not yet classified."""
    methods = []
    for data_type in terms(record.get('data_types'), *[d.get('data type') for d in downloads]):
        if data_type in ASSAY_METHODS:
            methods.append(ASSAY_METHODS[data_type])
        elif data_type not in NON_ASSAY_TYPES:
            raise ValueError(f'Unclassified TCIA data type {data_type!r}; add it to '
                             'ASSAY_METHODS or NON_ASSAY_TYPES')
    return ';'.join(terms(methods))


def publications(record):
    """Publication DOIs and direct PubMed IDs from TCIA's publication citations."""
    dois, pmids = [], []
    for citation in record.get('citations') or []:
        if citation.get('type') != 'Publication Citation':
            continue
        text = html.unescape(citation.get('html') or '')
        pmids.extend(PUBMED_LINK.findall(text))
        doi = DOI.search(citation.get('doi') or '') or DOI.search(text)
        if doi:
            dois.append(doi.group().rstrip('.,;)'))
    return terms(dois), terms(pmids)


def citation_names(creators):
    """All DataCite creators in citation order, deduplicated."""
    names = []
    for creator in creators or []:
        if creator.get('givenName') and creator.get('familyName'):
            names.append(f"{creator['givenName']} {creator['familyName']}")
        else:
            names.append(creator['name'])
    return ';'.join(terms(names))


def primary_disease(diseases, doi):
    """Use the DOI override, otherwise roll TCIA cancer types up to one INS disease."""
    override = PRIMARY_DISEASE_OVERRIDES.get(doi.casefold())
    if override is not None:
        return override
    reported = [d for d in diseases if d.casefold() != 'not applicable']
    substantive = [d for d in diseases if d.casefold() not in NON_DISEASE_TYPES]
    primary = ('Multiple Cancer Types' if len(substantive) > 1
               else next(iter(substantive or reported), 'Not Reported'))
    if primary not in DISEASE_MAP:
        raise ValueError(f'Unmapped TCIA primary disease for {doi}: {primary!r}')
    return DISEASE_MAP[primary]


def map_dataset(record, prefix, study_type, doi, citation, pubmed):
    diseases = terms(record.get('cancer_types'))
    primary = primary_disease(diseases, doi)
    downloads = [d for d in record.get(prefix + 'downloads') or [] if d]
    licenses = terms(*[(d.get('license') or {}).get('label') for d in downloads])
    publication_dois, pmids = publications(record)
    pmids = terms(pmids, [pubmed.get(d.lower()) for d in publication_dois])
    program = record.get('program') or {}
    related = [term for term in terms(record.get('species'), record.get('cancer_locations'),
                                      program.get('program_name'))
               if term.casefold() not in NON_RELATED_TERMS]
    title = record[prefix + 'title']
    if not title or not title.strip() or not record.get('url'):
        raise ValueError(f'Missing TCIA title or source URL for {doi}')
    count = record.get('subjects')
    if count is not None and count is not False and count != '':
        if not str(count).isdecimal():
            raise ValueError(f'Invalid TCIA subject count for {doi}: {count!r}')
        count = int(count)
    else:
        count = None
    return {
        'type': 'tcia_dataset',
        'dataset_uuid': str(uuid.uuid5(NAMESPACE, 'TCIA||' + doi.lower())),
        'dataset_source_repo': 'TCIA', 'dataset_title': title.strip(),
        'description': description(record, prefix),
        'dataset_source_id': doi, 'dataset_source_url': record['url'],
        'PI_name': citation_names(citation['creators']),
        'GPA': '', 'dataset_doc': '', 'dataset_pmid': ';'.join(pmids),
        'funding_source': funding(record, prefix),
        'release_date': (citation['registered'] or '')[:10],
        'limitations_for_reuse': ';'.join(sorted(licenses)),
        'assay_method': assay_methods(record, downloads), 'study_type': study_type,
        'primary_disease': primary, 'participant_count': count,
        'sample_count': None, 'study_links': 'https://doi.org/' + doi,
        'related_genes': '', 'related_diseases': ';'.join(diseases),
        'related_terms': ';'.join(related) or 'Not Reported',
    }


def gather_tcia_data():
    """Write the intermediate CSV only after both catalogs are fully mapped."""
    directory = Path(config.TCIA_INTERMED_DIR)
    directory.mkdir(parents=True, exist_ok=True)
    datasets = []
    seen = set()
    with requests.Session() as session:
        session.headers.update({'User-Agent': 'INS-Data (NCI Index of NCI Studies)'})
        session.mount('https://', HTTPAdapter(max_retries=Retry(
            total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504))))
        for endpoint, prefix, kind in CATALOGS:
            records = load_catalog(session, directory, endpoint)
            for record in records:
                doi = (record.get(prefix + 'doi') or '').strip()
                if not doi or doi.casefold() in seen:
                    raise ValueError(f'Missing or duplicate TCIA DOI {doi!r} in {endpoint}')
                seen.add(doi.casefold())
                datasets.append((record, prefix, kind, doi))
            print(f'TCIA {endpoint}: {len(records)}')
        citations = load_datacite(session, directory, [d[3] for d in datasets])
        pubmed = load_pubmed(session, directory, [
            doi for record, *_ in datasets for doi in publications(record)[0]])

    df = pd.DataFrame(map_dataset(r, prefix, kind, doi, citations[doi], pubmed)
                      for r, prefix, kind, doi in datasets)
    df['participant_count'] = df['participant_count'].astype('Int64')
    df.to_csv(config.TCIA_INTERMED_CSV, index=False)
    Path(config.TCIA_API_ERRORS).unlink(missing_ok=True)
    print(f'Gathered {len(df)} TCIA datasets: {config.TCIA_INTERMED_CSV}')
    return df


if __name__ == '__main__':
    gather_tcia_data()
