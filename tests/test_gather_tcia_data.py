from pathlib import Path
from unittest.mock import Mock, patch
from uuid import UUID, uuid5

import pandas as pd
import pytest
import requests

import config
from modules import gather_tcia_data as tcia
from modules.package_output_data import package_output_data, scan_output_tsv


def catalog_record(prefix, doi):
    return {
        prefix + 'doi': doi,
        prefix + 'title': 'Imaging Study',
        prefix + 'summary': False,
        prefix + 'abstract': "<p>Quantifying &lt;5 mm. <a href='/methods'>Protocol</a></p>",
        'url': 'https://www.cancerimagingarchive.net/collection/study/',
        'subjects': '20',
    }


def page(n, pages, total, records):
    return {'page': n, 'total_pages': pages, 'total': total, 'results': records,
            'include_hidden': False}


def test_paginated_gather_replay_and_package(tmp_path, monkeypatch):
    # Isolate all default data/report paths, including those of other sources.
    monkeypatch.chdir(tmp_path)
    collection = catalog_record('collection_', '10.1234/One')
    collection.update({
        'cancer_types': ['Glioblastoma', 'Metastatic disease'], 'species': ['Human'],
        'cancer_locations': ['Lung', False], 'program': {'program_name': 'TCGA'},
        'data_types': ['MR'],
        'collection_downloads': [
            {'data type': ['MR', 'Demographic'], 'license': {'label': 'Restricted'}},
            {'data type': ['Other'], 'license': {'label': 'CC BY 4.0'}},
        ],
        'collection_funding': '<table><tr><th>awardNumber</th>'
                              '<td>2021-REH-41</td><td>P30 CA68485</td></tr></table>',
        'collection_acknowledgements': '<p>Supported by NIH R01CA166119 and '
                                       'P30CA068485-45.</p>',
        'citations': [
            {'type': 'Publication Citation', 'doi': 'https://doi.org/10.5555/Paper',
             'html': ''},
            {'type': 'Publication Citation', 'doi': '',
             'html': '<a href="https://pubmed.ncbi.nlm.nih.gov/333/">PubMed</a> '
                     '<a href="https://doi.org/10.5555/near-miss">doi</a>'},
            {'type': 'TCIA Citation', 'doi': '10.5555/tcia', 'html': ''},
        ],
    })
    second = catalog_record('collection_', '10.1234/Two')
    second['cancer_types'] = ['Not Applicable']
    second.update({'cancer_locations': ['Not Applicable', 'VARIOUS'],
                   'program': {'program_name': 'Community'}})
    result = catalog_record('result_', '10.1234/Three')
    result.update({'result_summary': '<p>Preferred summary.</p><iframe></iframe>',
                   'subjects': 0, 'cancer_types': ['Disease B', 'Disease C', 'Non-Cancer'],
                   'result_downloads': [{'data type': ['Measurement']}]})
    catalog_pages = iter([page(1, 2, 2, [collection]), page(2, 2, 2, [second]),
                          page(1, 1, 1, [result])])
    creators = [{'givenName': 'First', 'familyName': 'Author'},
                {'name': 'Middle Author'}, {'name': 'Last Author'}]
    # PubMed finds one article per DOI, but only 111 lists the searched DOI.
    pubmed_hits = {'10.5555/paper[doi]': ['111'], '10.5555/near-miss[doi]': ['222']}

    def api(session, url, **params):
        if url.startswith(tcia.TCIA_API):
            payload = next(catalog_pages)
            assert params == {'page': payload['page'], 'per_page': 100, 'v': 1}
            return payload
        if url.endswith('esearch.fcgi'):
            return {'esearchresult': {'idlist': pubmed_hits[params['term']]}}
        if url.endswith('esummary.fcgi'):
            return {'result': {'uids': ['111', '222'],
                               '111': {'articleids': [{'idtype': 'doi', 'value': '10.5555/PAPER'}]},
                               '222': {'articleids': [{'idtype': 'doi', 'value': '10.5555/other'}]}}}
        doi = requests.utils.unquote(url.removeprefix(tcia.DATACITE_API + '/'))
        return {'data': {'attributes': {
            'doi': doi.lower(), 'creators': creators if doi.endswith('One') else creators[:1],
            'registered': '2016-01-24T15:05:36.000Z',
        }}}

    monkeypatch.setattr(tcia, 'get_json', api)
    monkeypatch.setattr(tcia.time, 'sleep', lambda _: None)
    tcia.gather_tcia_data()
    monkeypatch.setattr(tcia, 'get_json', Mock(side_effect=AssertionError('unexpected fetch')))
    tcia.gather_tcia_data()
    Path(config.OUTPUT_GATHERED_DIR).mkdir(parents=True)
    package_output_data()
    df = pd.read_csv(config.TCIA_OUTPUT_PATH, sep='\t', keep_default_na=False, dtype=str)
    assert len(df) == 3
    assert list(df.columns[:2]) == ['type', 'dataset_uuid']
    assert set(df.type) == {'dataset'}
    assert set(df.dataset_source_repo) == {'TCIA'}
    first, single, analysis = df.to_dict('records')
    assert first['dataset_uuid'] == str(uuid5(
        UUID('12345678-1234-5678-1234-567812345678'), 'TCIA||10.1234/one'))
    assert first['dataset_source_id'] == '10.1234/One'
    assert first['study_links'] == 'https://doi.org/10.1234/One'
    assert first['study_type'] == 'Imaging Collection'
    assert first['related_terms'] == 'Human;Lung;TCGA'
    assert first['PI_name'] == 'First Author;Middle Author;Last Author'
    assert single['PI_name'] == 'First Author'
    assert first['funding_source'] == '2021-REH-41;P30CA068485;R01CA166119'
    assert first['dataset_pmid'] == '333;111'
    assert first['release_date'] == '2016-01-24'
    assert first['limitations_for_reuse'] == 'CC BY 4.0;Restricted'
    assert first['assay_method'] == 'Magnetic Resonance Imaging (MRI)'
    assert first['primary_disease'] == 'Gliomas'
    assert first['related_diseases'] == 'Glioblastoma;Metastatic disease'
    assert 'https://www.cancerimagingarchive.net/methods' in first['description']
    assert single['primary_disease'] == 'Not Reported'
    assert single['related_terms'] == 'Not Reported'
    assert analysis['primary_disease'] == 'Multiple Cancer Types'
    assert analysis['study_type'] == 'Imaging Analysis Result'
    assert analysis['assay_method'] == ''
    assert analysis['description'] == '<p>Preferred summary.</p>'
    assert analysis['participant_count'] == '0'
    assert analysis['related_terms'] == 'Not Reported'
    assert analysis['dataset_doc'] == analysis['dataset_pmid'] == analysis['sample_count'] == ''
    assert not scan_output_tsv(config.TCIA_OUTPUT_PATH, 'tcia_dataset', config.COLUMN_CONFIGS)


def test_incomplete_catalog_not_cached(tmp_path):
    with patch.object(tcia, 'get_json', return_value=page(1, 1, 2, [{}])):
        with pytest.raises(ValueError, match='Incomplete TCIA'):
            tcia.load_catalog(Mock(), tmp_path, 'collections')
    assert not list(tmp_path.iterdir())


def test_primary_disease_mapping():
    assert tcia.primary_disease(['Various'], 'doi') == 'Multiple Cancer Types'
    assert tcia.primary_disease(['COVID-19 Infection', 'Non-Cancer'], 'doi') == 'Non-Cancer'
    assert tcia.primary_disease(['Metastatic disease'], 'doi') == 'Metastatic disease'
    assert tcia.primary_disease(['Wilms Tumor'], 'doi') == 'Wilms Tumor'
    with pytest.raises(ValueError, match="Unmapped TCIA primary disease for doi: 'Thymoma'"):
        tcia.primary_disease(['Thymoma'], 'doi')


@pytest.mark.parametrize('doi,diseases', [
    ('10.7937/RRSE-W278', ['Breast Cancer', 'Metastatic disease']),
    ('10.7937/3yat-e768', ['Metastatic disease']),
])
def test_doi_override_preserves_tcia_diseases(doi, diseases):
    record = catalog_record('collection_', doi)
    record['cancer_types'] = diseases
    row = tcia.map_dataset(record, 'collection_', 'Imaging Collection', doi,
                           {'creators': [], 'registered': ''}, {})
    assert row['primary_disease'] == 'Brain Cancer'
    assert row['related_diseases'] == ';'.join(diseases)


def test_unclassified_data_type_stops_mapping():
    with pytest.raises(ValueError, match="Unclassified TCIA data type 'Holography'"):
        tcia.assay_methods({'data_types': ['CT']}, [{'data type': ['Holography']}])


def test_api_error_report_redacts_api_key(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    session = Mock()
    session.get.side_effect = requests.HTTPError(
        '429 Client Error for url: https://example.org/?term=x&api_key=SECRET')
    with pytest.raises(RuntimeError):
        tcia.get_json(session, 'https://example.org/', term='x', api_key='SECRET')
    assert 'SECRET' not in Path(config.TCIA_API_ERRORS).read_text()


@pytest.mark.parametrize('bad_doi', ['', '10.1234/test'])
def test_invalid_identity_stops_before_enrichment(tmp_path, monkeypatch, bad_doi):
    monkeypatch.chdir(tmp_path)
    records = [[catalog_record('collection_', '10.1234/TEST')],
               [catalog_record('result_', bad_doi)]]
    with patch.object(tcia, 'load_catalog', side_effect=records):
        with pytest.raises(ValueError, match='Missing or duplicate'):
            tcia.gather_tcia_data()
    assert not Path(config.TCIA_INTERMED_CSV).exists()


def test_datacite_error_report_and_retry_only_missing(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    session = Mock()
    response = Mock()
    response.json.return_value = {'data': {'attributes': {
        'doi': '10.1234/one', 'creators': [], 'registered': None}}}
    session.get.side_effect = [response, requests.Timeout('timed out')]
    dois = ['10.1234/one', '10.1234/two']
    with pytest.raises(RuntimeError, match='Unable to read'):
        tcia.load_datacite(session, tmp_path, dois)
    report = pd.read_csv(config.TCIA_API_ERRORS)
    assert report.iloc[0]['url'].endswith('10.1234%2Ftwo')
    session.get.reset_mock(side_effect=True)
    response.json.return_value['data']['attributes']['doi'] = dois[1]
    session.get.return_value = response
    assert set(tcia.load_datacite(session, tmp_path, dois)) == set(dois)
    session.get.assert_called_once()


@pytest.mark.live_api
def test_live_collection_schema():
    with requests.Session() as session:
        page_one = tcia.get_json(session, f'{tcia.TCIA_API}/collections/',
                                 page=1, per_page=1, v=1)
    record, = page_one['results']
    assert page_one['total'] >= 1
    assert record['collection_doi'] and record['collection_title']
