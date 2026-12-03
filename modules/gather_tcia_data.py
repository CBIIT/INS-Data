"""Gather visible TCIA Collections and Analysis Results for INS.

Run independently of the Qualtrics pipeline: python -m modules.gather_tcia_data
"""

import html
import json
import re
import uuid
from pathlib import Path
from urllib.parse import quote

import nh3
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from tqdm import tqdm
from urllib3.util.retry import Retry

import config


TCIA_API = 'https://cancerimagingarchive.net/api/v2'
DATACITE_API = 'https://api.datacite.org/dois'
NAMESPACE = uuid.UUID('12345678-1234-5678-1234-567812345678')
# Endpoint, WordPress field prefix, INS study_type
CATALOGS = [('collections', 'collection_', 'Collection'),
            ('analysis-results', 'result_', 'Analysis Result')]
NIH_AWARD = re.compile(
    r'\b(?:\d?[A-Z][A-Z0-9]\d[ -]*[A-Z]{2}[ -]*\d{5,6}(?:-\d{2})?'
    r'|HHSN\d+[A-Z]?|75N\d+[A-Z0-9]+)\b')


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
        pd.DataFrame([{'url': url, 'params': str(params), 'error': str(exc)}]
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
    return ';'.join(terms(awards))


def citation_names(creators):
    if not creators:
        return ''
    names = []
    for creator in (creators[0], creators[-1]):
        if creator.get('givenName') and creator.get('familyName'):
            names.append(f"{creator['givenName']} {creator['familyName']}")
        else:
            names.append(creator['name'])
    return ';'.join(terms(names))


def map_dataset(record, prefix, study_type, doi, citation):
    diseases = terms(record.get('cancer_types'))
    substantive = [d for d in diseases if d.casefold() != 'not applicable']
    primary = ('Multiple Cancer Types' if len(substantive) > 1
               else next(iter(substantive), 'Not Reported'))
    downloads = [d for d in record.get(prefix + 'downloads') or [] if d]
    licenses = terms(*[(d.get('license') or {}).get('label') for d in downloads])
    methods = terms(record.get('data_types'), *[d.get('data type') for d in downloads])
    program = record.get('program') or {}
    related = terms(record.get('species'), record.get('cancer_locations'),
                    program.get('program_name'))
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
        'dataset_uuid': str(uuid.uuid5(NAMESPACE, 'TCIA||' + doi)),
        'dataset_source_repo': 'TCIA', 'dataset_title': title.strip(),
        'description': description(record, prefix),
        'dataset_source_id': doi, 'dataset_source_url': record['url'],
        'PI_name': citation_names(citation['creators']),
        'GPA': '', 'dataset_doc': '', 'dataset_pmid': '',
        'funding_source': funding(record, prefix),
        'release_date': (citation['registered'] or '')[:10],
        'limitations_for_reuse': ';'.join(sorted(licenses)),
        'assay_method': ';'.join(methods), 'study_type': study_type,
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

    df = pd.DataFrame(map_dataset(r, prefix, kind, doi, citations[doi])
                      for r, prefix, kind, doi in datasets)
    df['participant_count'] = df['participant_count'].astype('Int64')
    df.to_csv(config.TCIA_INTERMED_CSV, index=False)
    Path(config.TCIA_API_ERRORS).unlink(missing_ok=True)
    print(f'Gathered {len(df)} TCIA datasets: {config.TCIA_INTERMED_CSV}')
    return df


if __name__ == '__main__':
    gather_tcia_data()
