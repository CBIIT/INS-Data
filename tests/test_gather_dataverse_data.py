from pathlib import Path
from unittest.mock import Mock
from uuid import uuid5

import pandas as pd
import pytest

import config
from modules import gather_dataverse_data as dv
from modules.package_output_data import package_output_data


def hit(entity, pid):
    return {'entity_id': entity, 'global_id': pid, 'type': 'dataset', 'versionState': 'RELEASED',
            'versionId': entity * 10, 'identifier_of_dataverse': 'harvard',
            'name': f'Study {entity}', 'url': 'https://doi.org/' + pid.split(':', 1)[1]}


def page(start, items, total):
    return {'total_count': total, 'start': start, 'count_in_response': len(items), 'items': items}


def field(name, value):
    return {'typeName': name, 'typeClass': 'primitive', 'value': value}


def compound(name, *entries):
    return {'typeName': name, 'typeClass': 'compound',
            'value': [{k: field(k, v) for k, v in entry.items()} for entry in entries]}


def version(h):
    return {'id': h['versionId'], 'datasetId': h['entity_id'], 'versionState': 'RELEASED',
            'datasetPersistentId': h['global_id'], 'metadataBlocks': {'citation': {'fields': [
                field('title', h['name']), compound('dsDescription', {'dsDescriptionValue': 'N/A'})
            ]}}}


def test_gather_resume_enrich_and_package(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    study = hit(1, 'doi:10.1234/STUDY')
    other = hit(3, 'doi:10.5555/OTHER')
    versions = {h['entity_id']: version(h) for h in (study, other)}
    versions[1].update({'publicationDate': '2024-03-19', 'license': {'name': 'CC BY 4.0'},
                        'termsOfAccess': '<p>Approval required.</p>'})
    blocks = versions[1]['metadataBlocks']
    blocks['biomedical'] = {'fields': [field('studyDesignType', ['Cohort']),
                                       field('studyAssayTechnologyType', ['Mass spectrometry'])]}
    blocks['citation']['fields'].extend([
        compound('dsDescription', {'dsDescriptionValue': '<p>Caf\u00e9<script>bad()</script></p>'}),
        compound('author', {'authorName': 'Research Group'}, {'authorName': 'Doe, A.'}),
        compound('keyword', {'keywordValue': 'genetics'}, {'keywordValue': 'Genetics'}),
        field('subject', ['Medicine']), field('relatedMaterial', ['doi:10.9999/a<b>;2-A']),
        compound('grantNumber', {'grantNumberValue': '5R01CA123456-01'}),
        compound('publication', {'publicationIDType': 'pmid', 'publicationIDNumber': '12345'},
                 {'publicationURL': 'https://doi.org/10.5678/Paper\u200b'},
                 {'publicationIDType': 'doi', 'publicationIDNumber': 'doi:10.1234/Study'}),
    ])
    versions[3].update({'productionDate': '1998-06-01', 'distributionDate': '1998',
                        'releaseTime': '2024-02-05T00:00:00Z'})
    calls = []

    def api(session, url, **params):
        calls.append(url)
        if url.endswith('/search'):
            assert params['type'] == 'dataset' and params['q'] == '"National Cancer Institute"'
            assert params['show_entity_ids'] == 'true' and params['subtree'] == 'harvard'
            assert params['fq'] == 'metadataSource:"Harvard Dataverse"'
            data = page(0, [study], 2) if params['start'] == 0 else page(1, [other], 2)
        elif url.endswith('esearch.fcgi'):
            assert params['term'] == '10.5678/paper[doi]'
            return {'esearchresult': {'idlist': ['6789']}}
        elif url.endswith('esummary.fcgi'):
            return {'result': {'uids': ['6789'], '6789': {
                'articleids': [{'idtype': 'doi', 'value': '10.5678/Paper'}]}}}
        else:
            assert url.endswith('/versions/:latest-published') and params == {'excludeFiles': 'true'}
            entity = int(url.split('/')[-3])
            if entity == 3 and calls.count(url) == 1:
                raise TimeoutError('interrupted')
            data = versions[entity]
        return {'status': 'OK', 'data': data}

    monkeypatch.setattr(dv, 'get_json', api)
    with pytest.raises(TimeoutError):
        dv.gather_dataverse_data()
    assert not Path(config.DATAVERSE_INTERMED_CSV).exists()
    intermediate = dv.gather_dataverse_data()
    assert sum(url.endswith('/search') for url in calls) == 2
    assert sum('/datasets/1/' in url for url in calls) == 1
    monkeypatch.setattr(dv, 'get_json', Mock(side_effect=AssertionError('unexpected fetch')))
    pd.testing.assert_frame_equal(dv.gather_dataverse_data(), intermediate)

    Path(config.OUTPUT_GATHERED_DIR).mkdir(parents=True)
    package_output_data()
    result = pd.read_csv(config.DATAVERSE_OUTPUT_PATH, sep='\t', dtype=str, keep_default_na=False)
    assert list(result) == list(config.COLUMN_CONFIGS['dataverse_dataset']['keep_and_rename'])
    first, second = result.to_dict('records')
    assert set(result['type']) == {'dataset'} and set(result['dataset_source_repo']) == {'Dataverse'}
    assert first['dataset_source_id'] == '10.1234/STUDY'
    assert first['dataset_source_url'] == (
        'https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.1234/STUDY')
    assert first['dataset_uuid'] == str(uuid5(dv.UUID_NAMESPACE, 'Dataverse||doi:10.1234/study'))
    assert first['dataset_title'] == 'Study 1' and first['description'] == '<p>Caf&#233;</p>'
    assert first['release_date'] == '03/19/2024' and second['release_date'] == ''
    assert first['PI_name'] == 'Research Group;Doe, A.'
    assert first['related_terms'] == 'Medicine;genetics'
    assert first['dataset_pmid'] == '12345;6789' and first['funding_source'] == 'R01CA123456'
    assert first['limitations_for_reuse'] == 'CC BY 4.0;Approval required.'
    assert first['study_type'] == 'Cohort' and first['assay_method'] == 'Mass spectrometry'
    assert first['study_links'].split(';') == ['https://doi.org/10.1234/STUDY',
                                               'https://pubmed.ncbi.nlm.nih.gov/12345/',
                                               'https://doi.org/10.5678/Paper',
                                               'https://doi.org/10.9999/a%3Cb%3E%3B2-A']
    assert second['dataset_source_id'] == '10.5555/OTHER'
    assert second['dataset_source_url'] == (
        'https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.5555/OTHER')
    assert second['study_links'] == 'https://doi.org/10.5555/OTHER'
    assert second['description'] == 'No description provided within dataset source: Dataverse'
    assert not second['participant_count'] and not second['sample_count']


@pytest.mark.parametrize('bad_page', [page(1, [], 2), page(1, [hit(1, 'doi:10.1234/A')], 2),
                                      page(1, [hit(2, 'doi:10.1234/a')], 2),
                                      page(1, [hit(2, 'hdl:1902.1/1234')], 2)])
def test_incomplete_or_repeated_page_cannot_be_cached(tmp_path, monkeypatch, bad_page):
    monkeypatch.setattr(dv, 'get_dataverse_data', Mock(side_effect=[
        page(0, [hit(1, 'doi:10.1234/A')], 2), bad_page]))
    with pytest.raises(ValueError, match='Dataverse (search|persistent)'):
        dv.get_dataverse_search_records(None, str(tmp_path / 'search.json'))
    assert not list(tmp_path.iterdir())


def test_changed_search_or_version_cannot_reuse_snapshot(tmp_path, monkeypatch):
    h = hit(1, 'doi:10.1234/A')
    monkeypatch.setattr(dv, 'get_dataverse_data', Mock(return_value=page(0, [h], 1)))
    dv.get_dataverse_search_records(None, str(tmp_path / 'search.json'))
    monkeypatch.setitem(config.DATAVERSE_SEARCH_PARAMS, 'q', 'another phrase')
    with pytest.raises(ValueError, match='search settings changed'):
        dv.get_dataverse_search_records(None, str(tmp_path / 'search.json'))
    monkeypatch.setattr(dv, 'get_dataverse_data', Mock(return_value=dict(version(h), id=11)))
    with pytest.raises(ValueError, match='no longer matches'):
        dv.get_published_version(None, str(tmp_path / 'published_versions'), h)
    assert not (tmp_path / 'published_versions').exists()


@pytest.mark.parametrize('publication', [
    {'publicationURL': 'https://doi.org/10.9999/a%3Cb%3E%3B2-A'},
    {'publicationIDType': 'doi',
     'publicationIDNumber': 'https://dx.doi.org/10.9999/a%3Cb%3E%3B2-A'},
    {'publicationCitation': 'See https://doi.org/10.9999/a%3Cb%3E%3B2-A?ref=source#note.'},
])
def test_encoded_publication_doi_url_is_normalized_before_deduplication(publication):
    links, pmids, dois = dv.get_publication_refs([
        publication, {'publicationIDType': 'doi', 'publicationIDNumber': '10.9999/a<b>;2-A'}
    ], '10.1234/dataset')
    assert links == ['https://doi.org/10.9999/a%3Cb%3E%3B2-A']
    assert not pmids
    assert dois == ['10.9999/a<b>;2-a']


def test_pubmed_verifies_doi_and_retries_failed_searches(tmp_path, monkeypatch):
    path = str(tmp_path / 'dataverse_pmid_mapping.csv')
    fail = True
    queries = []

    def api(session, url, **params):
        if url.endswith('esearch.fcgi'):
            queries.append(params['term'])
            if params['term'] == '10.1234/none[doi]':
                return {'esearchresult': {'idlist': []}}
            if fail:
                raise TimeoutError('PubMed unavailable')
            return {'esearchresult': {'idlist': [
                '111' if params['term'] == '10.1234/match[doi]' else '222']}}
        return {'result': {'uids': ['111', '222'],
                           '111': {'articleids': [{'idtype': 'doi', 'value': '10.1234/MATCH'}]},
                           '222': {'articleids': [{'idtype': 'doi', 'value': '10.1234/other'}]}}}

    monkeypatch.setattr(dv, 'get_json', api)
    monkeypatch.setattr(dv.time, 'sleep', lambda _: None)
    dois = ['10.1234/none', '10.1234/match', '10.1234/near-miss']
    assert dv.get_pmids_for_dois(None, dois, path) == {'10.1234/none': ''}
    fail = False
    result = dv.get_pmids_for_dois(None, dois, path)
    assert result == {'10.1234/none': '', '10.1234/match': '111', '10.1234/near-miss': ''}
    assert queries.count('10.1234/none[doi]') == 1
    assert pd.read_csv(path, dtype=str, keep_default_na=False).values.tolist() == [
        ['10.1234/none', '', '0'], ['10.1234/match', '111', '1'], ['10.1234/near-miss', '', '1']]
    monkeypatch.setattr(dv, 'get_json', Mock(side_effect=AssertionError('unexpected fetch')))
    assert dv.get_pmids_for_dois(None, dois, path) == result


def test_pubmed_retries_unusable_summaries_without_requerying_verified_doi(tmp_path, monkeypatch):
    path = tmp_path / 'dataverse_pmid_mapping.csv'
    doi_pmids = {'10.1234/verified': '111', '10.1234/missing': '222',
                 '10.1234/error': '333', '10.1234/no-article-ids': '444'}
    summaries = {pmid: {'articleids': [{'idtype': 'doi', 'value': doi}]}
                 for doi, pmid in doi_pmids.items()}
    queries = []

    def api(session, url, **params):
        if url.endswith('esearch.fcgi'):
            doi = params['term'].removesuffix('[doi]')
            queries.append(doi)
            return {'esearchresult': {'idlist': [doi_pmids[doi]]}}
        if params['id'] == '111,222,333,444':
            return {'result': {'uids': ['111', '222', '333', '444'],
                               '111': summaries['111'], '333': {'error': 'Unavailable'},
                               '444': {'uid': '444'}}}
        assert params['id'] == '222,333,444'
        return {'result': {pmid: summaries[pmid] for pmid in params['id'].split(',')}}

    monkeypatch.setattr(dv, 'get_json', api)
    monkeypatch.setattr(dv.time, 'sleep', lambda _: None)
    dois = list(doi_pmids)
    assert dv.get_pmids_for_dois(None, dois, str(path)) == {'10.1234/verified': '111'}
    assert pd.read_csv(path, dtype=str, keep_default_na=False).values.tolist() == [
        ['10.1234/verified', '111', '1']]
    assert dv.get_pmids_for_dois(None, dois, str(path)) == doi_pmids
    assert queries == dois + dois[1:]


def test_nci_awards_use_institute_code_and_intramural_funder():
    funding = [
        {'award': {'number': '5R01CA123456-01; P50 CA98131; R01CA123456'}},
        {'funder': {'name': 'National Cancer Institute'},
         'award': {'number': 'ZIABC011798; R01HL123456'}},
        {'funder': {'name': 'National Cancer Institute, Italy'},
         'award': {'number': 'ZIABC011799'}},
        {'award': {'number': 'ZIABC011800'}},
    ]
    assert dv.get_nci_core_projects(funding) == ['R01CA123456', 'P50CA098131', 'ZIABC011798']


def test_docs_map_multiple_programs_and_deduplicate(tmp_path, monkeypatch):
    project_path, program_path = tmp_path / 'projects.csv', tmp_path / 'programs.csv'
    monkeypatch.setattr(config, 'PROJECTS_INTERMED_PATH', str(project_path))
    monkeypatch.setattr(config, 'PROGRAMS_INTERMED_PATH', str(program_path))
    pd.DataFrame({'project_id': ['R01CA123456', 'R01CA123456', 'P50CA098131'],
                  'program.program_id': ['P1', 'P2', 'P2']}).to_csv(project_path, index=False)
    pd.DataFrame({'program_id': ['P1', 'P2'], 'doc': ['DCCPS; DCB', 'DCB']}).to_csv(
        program_path, index=False)
    assert dv.get_docs_for_projects([['R01CA123456', 'P50CA098131'], ['unmatched'], []]) == (
        ['P1;P2', '', ''], ['DCB;DCCPS', '', ''])


@pytest.mark.live_api
def test_public_search_and_native_metadata_agree(tmp_path):
    with dv.build_dataverse_session() as session:
        page = dv.get_dataverse_data(session, 'search', **{**config.DATAVERSE_SEARCH_PARAMS,
                                 'per_page': 1, 'show_entity_ids': 'true'})
        h, = page['items']
        published = dv.get_published_version(session, str(tmp_path), h)
    assert dv.get_block_fields(published, 'citation')['title']
