"""
test_apply_iotn_catalog.py

Pytest test suite for the apply_iotn_catalog.py module.
"""

from pathlib import Path

import pandas as pd
import pytest
from unittest.mock import patch

import config
from modules import apply_iotn_catalog as iotn
from modules.apply_iotn_catalog import (
    append_delimited,
    apply_iotn_catalog,
    apply_tags,
    find_missing_siblings,
    find_unknown_diseases,
    normalize_id,
    plain_value,
    read_iotn_tags,
    standardize_additional_rows,
)


CATALOG_URL = config.IOTN_CATALOG_URL

TAG_COLUMNS = ['dataset_source_repo', 'dataset_source_id', 'related_terms',
               'primary_disease', 'related_diseases']


# ============================================================
# Fixtures
# ============================================================

def make_tags_csv(path, rows, extra_columns=()):
    """Write an IOTN tags CSV from dicts. Missing cells are blank."""
    columns = TAG_COLUMNS + list(extra_columns)
    pd.DataFrame([{c: r.get(c, '') for c in columns} for r in rows]).to_csv(
        path, index=False)
    return path


def make_output(rows):
    """Build a packaged-output-style DataFrame from dicts (all text)."""
    columns = ['dataset_source_id', 'primary_disease', 'related_diseases',
               'related_terms', 'study_links', 'funding_source']
    return pd.DataFrame([{c: r.get(c, '') for c in columns} for r in rows])


def tag(source, source_id, terms='', primary='', related='', file_row=2, **extra):
    """One entry of the dict read_iotn_tags returns."""
    return {(source, source_id): {
        'dataset_source_repo': source, 'dataset_source_id': source_id,
        'related_terms': terms, 'primary_disease': primary,
        'related_diseases': related, 'file_row': file_row, **extra}}


# ============================================================
# Tags file
# ============================================================

class TestReadIotnTags:

    def test_reads_rows_and_normalizes_ids_and_ignores_reference_columns(self, tmp_path):
        path = make_tags_csv(tmp_path / 'tags.csv', [
            {'dataset_source_repo': 'dbGaP', 'dataset_source_id': ' PHS001657 ',
             'related_terms': 'ARTNet;DRSN;IOTN', 'title': 'ignored'},
            {},    # fully blank row
            {'dataset_source_repo': 'geo', 'dataset_source_id': 'gse12',
             'primary_disease': 'Lung Cancer', 'related_diseases': 'Breast Cancer'},
        ], extra_columns=['title'])

        tags = read_iotn_tags(path)

        assert set(tags) == {('dbGaP', 'phs001657'), ('GEO', 'GSE12')}
        assert tags[('dbGaP', 'phs001657')]['related_terms'] == 'ARTNet;DRSN;IOTN'
        assert tags[('dbGaP', 'phs001657')]['file_row'] == 2    # Excel row (header is 1)
        assert tags[('GEO', 'GSE12')]['file_row'] == 4
        assert tags[('GEO', 'GSE12')]['primary_disease'] == 'Lung Cancer'

    def test_reports_every_problem_with_excel_row_numbers(self, tmp_path):
        path = make_tags_csv(tmp_path / 'tags.csv', [
            {'dataset_source_repo': 'dbGaP', 'dataset_source_id': 'phs001657.v2.p1'},
            {'dataset_source_repo': 'SRA', 'dataset_source_id': 'GSE12'},
            {'dataset_source_repo': 'IOTN Catalog', 'dataset_source_id': 'GSE13'},
            {'dataset_source_repo': 'GEO', 'dataset_source_id': 'GSE14'},
            {'dataset_source_repo': 'GEO', 'dataset_source_id': 'gse14'},
        ])

        with pytest.raises(ValueError) as error:
            read_iotn_tags(path)

        message = str(error.value)
        assert "row 2: dataset_source_id 'phs001657.v2.p1' is not a clean dbGaP ID" in message
        assert "row 3: dataset_source_id 'GSE12' is not a clean SRA ID" in message
        assert "row 4: dataset_source_repo 'IOTN Catalog'" in message
        assert "row 6: GEO GSE14 is already on row 5" in message

    def test_missing_required_column_is_rejected(self, tmp_path):
        path = tmp_path / 'tags.csv'
        pd.DataFrame({'dataset_source_repo': ['GEO'],
                      'dataset_source_id': ['GSE1']}).to_csv(path, index=False)

        with pytest.raises(ValueError, match='related_terms'):
            read_iotn_tags(path)


class TestNormalizeId:

    def test_dbgap_version_is_dropped_and_others_uppercased(self):
        assert normalize_id('dbGaP', 'PHS001657.v2.p1') == 'phs001657'
        assert normalize_id('GEO', ' gse12 ') == 'GSE12'


class TestFindMissingSiblings:

    def frames(self):
        link = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='
        return {
            'SRA': make_output([
                {'dataset_source_id': 'SRP1', 'study_links': link + 'GSE1'},
                {'dataset_source_id': 'SRP2', 'study_links': link + 'GSE2'},
                {'dataset_source_id': 'SRP3', 'study_links': link + 'GSE3'},
                {'dataset_source_id': 'SRP4', 'study_links': link + 'GSE404'}]),
            'GEO': make_output([{'dataset_source_id': 'GSE1'},
                                {'dataset_source_id': 'GSE2'},
                                {'dataset_source_id': 'GSE3'}]),
        }

    def test_reports_pairs_where_only_one_side_is_listed(self):
        tags = {**tag('GEO', 'GSE1'), **tag('SRA', 'SRP1'),    # both: fine
                **tag('GEO', 'GSE2'),                          # SRP2 missing
                **tag('SRA', 'SRP4')}                          # GSE404 not in INS: ignored

        assert find_missing_siblings(tags, self.frames()) == [
            ('GEO GSE2', 'SRA SRP2')]

    def test_unlisted_pairs_and_missing_frames_report_nothing(self):
        assert find_missing_siblings({}, self.frames()) == []
        assert find_missing_siblings(tag('GEO', 'GSE1'), {'GEO': self.frames()['GEO']}) == []


class TestFindUnknownDiseases:

    def test_flags_terms_no_ins_record_uses_as_primary_disease(self):
        frames = {'GEO': make_output([{'dataset_source_id': 'GSE1',
                                       'primary_disease': 'Lung Cancer'},
                                      {'dataset_source_id': 'GSE2',
                                       'primary_disease': 'Breast Cancer; Lung Cancer'}])}
        tags = {**tag('GEO', 'GSE1', primary='lung cancer', related='Breast Cancer;Skin Carcinoma'),
                **tag('SRA', 'SRP1', primary='Leukemia')}

        assert find_unknown_diseases(tags, frames) == ['Leukemia', 'Skin Carcinoma']


# ============================================================
# Delimited-cell helpers
# ============================================================

class TestAppendDelimited:

    def test_appends_with_the_existing_separator(self):
        assert append_delimited('a;b', ['c']) == 'a;b;c'
        assert append_delimited('a; b', ['c']) == 'a; b; c'
        assert append_delimited('', ['c', 'd']) == 'c;d'

    def test_existing_values_are_not_repeated_and_cell_is_untouched(self):
        assert append_delimited('a;IOTN', ['iotn']) == 'a;IOTN'

    def test_urls_match_ignoring_case_and_trailing_slash(self):
        cell = 'https://www.IOTNmoonshot.org/en/resources/data-sharing-catalog/'

        assert append_delimited(cell, [CATALOG_URL], key=iotn.normalize_url) == cell


class TestPlainValue:

    def test_biopython_elements_become_plain_text(self):
        from Bio.Entrez.Parser import IntegerElement
        assert plain_value(IntegerElement(6, 'n_samples', {}, 'n_samples')) == '6'
        assert plain_value('') == ''
        assert plain_value(None) == ''


# ============================================================
# Tagging
# ============================================================

class TestApplyTags:

    def test_geo_without_disease_gets_primary_and_related_diseases(self):
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Not Reported',
                           'related_terms': 'Homo sapiens',
                           'study_links': 'https://ftp.ncbi.nlm.nih.gov/geo/GSE1/'}])
        tags = tag('GEO', 'GSE1', 'ARTNet;IOTN', 'Lung Cancer', 'Breast Cancer', file_row=7)

        changes = apply_tags(df, 'GEO', tags)

        row = df.iloc[0]
        assert row['primary_disease'] == 'Lung Cancer'
        assert row['related_diseases'] == 'Breast Cancer'
        assert row['related_terms'] == 'Homo sapiens;ARTNet;IOTN'
        assert row['study_links'].endswith(f';{CATALOG_URL}')
        assert {c['field'] for c in changes} == {
            'primary_disease', 'related_diseases', 'related_terms', 'study_links'}
        assert {c['iotn_file_row'] for c in changes} == {7}

    def test_existing_primary_disease_is_not_overwritten(self):
        df = make_output([{'dataset_source_id': 'SRP1', 'primary_disease': 'Leukemias'}])

        apply_tags(df, 'SRA', tag('SRA', 'SRP1', 'IOTN', 'Lung Cancer', 'Breast Cancer'))

        assert df.at[0, 'primary_disease'] == 'Leukemias'
        assert df.at[0, 'related_diseases'] == ''

    def test_dbgap_diseases_are_never_touched(self):
        df = make_output([{'dataset_source_id': 'phs000001', 'primary_disease': 'Not Reported'}])

        apply_tags(df, 'dbGaP', tag('dbGaP', 'phs000001', 'DRSN;IOTN', 'Lung Cancer'))

        assert df.at[0, 'primary_disease'] == 'Not Reported'
        assert df.at[0, 'related_diseases'] == ''
        assert df.at[0, 'related_terms'] == 'DRSN;IOTN'

    def test_blank_terms_still_link_the_catalog_but_add_no_term(self):
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Breast Cancer',
                           'related_terms': 'Mus musculus'}])

        apply_tags(df, 'GEO', tag('GEO', 'GSE1'))

        assert df.at[0, 'related_terms'] == 'Mus musculus'
        assert df.at[0, 'study_links'] == CATALOG_URL

    def test_blank_primary_in_file_leaves_missing_disease_alone(self):
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Not Reported'}])

        apply_tags(df, 'GEO', tag('GEO', 'GSE1', 'IOTN'))

        assert df.at[0, 'primary_disease'] == 'Not Reported'

    def test_second_pass_changes_nothing(self):
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Not Reported'}])
        tags = tag('GEO', 'GSE1', 'IOTN', 'Lung Cancer', 'Breast Cancer')

        apply_tags(df, 'GEO', tags)
        snapshot = df.copy()

        assert apply_tags(df, 'GEO', tags) == []
        pd.testing.assert_frame_equal(df, snapshot)

    def test_records_not_in_tags_file_are_left_alone(self):
        df = make_output([{'dataset_source_id': 'GSE999', 'primary_disease': 'Not Reported'}])
        snapshot = df.copy()

        assert apply_tags(df, 'GEO', tag('GEO', 'GSE1', 'IOTN')) == []
        pd.testing.assert_frame_equal(df, snapshot)


# ============================================================
# Additional IOTN studies
# ============================================================

class TestAdditionalDbgapFiles:

    @pytest.fixture
    def workspace(self, tmp_path, monkeypatch):
        intermediate = tmp_path / 'intermediate'
        intermediate.mkdir()
        cache_path = intermediate / 'iotn_additional_dbgap.csv'
        pd.DataFrame([{'accession': 'phs000001', 'name': 'Cached study',
                       'dataset_uuid': 'existing-uuid'}]).to_csv(cache_path, index=False)
        input_path = tmp_path / 'download.csv'
        pd.DataFrame([
            {col: (accession if col == 'accession' else '')
             for col in iotn.DBGAP_CSV_REQUIRED_COLS}
            for accession in ['phs000002.v1.p1', 'phs000099.v1.p1']
        ]).to_csv(input_path, index=False)
        reports = tmp_path / 'reports'
        reports.mkdir()
        for name, path in {
            'IOTN_ADDITIONAL_DBGAP_CSV': input_path,
            'IOTN_INTERMED_DIR': intermediate,
            'IOTN_ADDITIONAL_DBGAP_PATH': cache_path,
            'IOTN_DBGAP_API_ERRORS': reports / 'metadata_errors.csv',
            'IOTN_DBGAP_SSTR_ERRORS': reports / 'sstr_errors.csv',
        }.items():
            monkeypatch.setattr(config, name, str(path))
        return intermediate, cache_path

    def test_keeps_merged_cache_and_removes_handoff_files(self, workspace):
        intermediate, cache_path = workspace
        scratch_paths = []

        def gather(input_csv, **paths):
            download = pd.read_csv(input_csv, keep_default_na=False)
            assert download.accession.tolist() == ['phs000002.v1.p1']
            scratch_paths.extend(Path(p) for p in [
                input_csv, paths['meta_path'], paths['sstr_path'], paths['output_path']])
            Path(paths['meta_path']).write_text('{}')
            Path(paths['sstr_path']).write_text('{}')
            pd.DataFrame([{'accession': 'phs000002', 'name': 'Additional study',
                           'dataset_uuid': 'new-uuid'}]).to_csv(paths['output_path'], index=False)

        with patch.object(iotn, 'gather_dbgap_data', side_effect=gather) as fetch:
            rows, reasons = iotn.gather_additional_studies(
                'dbGaP', {'phs000001', 'phs000002', 'phs000003'})
            cached, cached_reasons = iotn.gather_additional_studies(
                'dbGaP', {'phs000001', 'phs000002'})

        assert set(rows.accession) == {'phs000001', 'phs000002'}
        assert set(reasons) == {'phs000003'}
        assert 'not in' in reasons['phs000003']
        pd.testing.assert_frame_equal(rows, cached)
        assert cached_reasons == {}
        assert fetch.call_count == 1
        assert all(not p.exists() for p in scratch_paths)
        assert list(intermediate.iterdir()) == [cache_path]
        assert pd.read_csv(cache_path).dataset_uuid.tolist() == ['existing-uuid', 'new-uuid']

    def test_failure_cleans_handoffs_without_losing_cache_or_error_report(self, workspace):
        intermediate, cache_path = workspace
        before = cache_path.read_bytes()
        scratch_dirs = []

        def fail(input_csv, **paths):
            scratch_dirs.append(Path(input_csv).parent)
            Path(paths['meta_path']).write_text('{}')
            Path(paths['sstr_path']).write_text('{}')
            Path(paths['output_path']).write_text('partial result')
            Path(paths['meta_errors_path']).write_text('accession,error\nphs000002,failed\n')
            raise RuntimeError('dbGaP fetch failed')

        with patch.object(iotn, 'gather_dbgap_data', side_effect=fail):
            with pytest.raises(RuntimeError, match='dbGaP fetch failed'):
                iotn.gather_additional_studies('dbGaP', {'phs000001', 'phs000002'})

        assert all(not path.exists() for path in scratch_dirs)
        assert cache_path.read_bytes() == before
        assert list(intermediate.iterdir()) == [cache_path]
        assert 'phs000002,failed' in Path(config.IOTN_DBGAP_API_ERRORS).read_text()


class TestStandardizeAdditionalRows:

    def test_fills_only_nonblank_optional_columns(self):
        gathered = pd.DataFrame([{'dataset_source_id': 'GSE404', 'funding_source': 'kept',
                                  'dataset_doc': 'from NCBI'}])
        output_columns = ['dataset_source_id', 'funding_source', 'dataset_doc', 'GPA']
        tags = tag('GEO', 'GSE404', funding_source='', dataset_doc='https://doc', GPA='GPA-1')

        with patch.object(iotn, 'standardize_data', side_effect=lambda df, *_: df):
            rows = standardize_additional_rows(gathered, 'GEO', output_columns, tags)

        assert rows.iloc[0].to_dict() == {
            'dataset_source_id': 'GSE404', 'funding_source': 'kept',
            'dataset_doc': 'https://doc', 'GPA': 'GPA-1'}


# ============================================================
# End-to-end overlay on synthetic files
# ============================================================

class TestApplyIotnCatalogWorkflow:

    @pytest.fixture
    def workspace(self, tmp_path, monkeypatch):
        make_tags_csv(tmp_path / 'tags.csv', [
            {'dataset_source_repo': 'GEO', 'dataset_source_id': 'GSE1',
             'related_terms': 'ARTNet;IOTN', 'primary_disease': 'Lung Cancer'},
            {'dataset_source_repo': 'GEO', 'dataset_source_id': 'GSE404',
             'related_terms': 'IOTN', 'primary_disease': 'Breast Cancer',
             'related_diseases': 'Lung Cancer', 'funding_source': 'NCI'},
        ], extra_columns=['funding_source', 'title'])

        geo_path = tmp_path / 'gathered' / 'geo_datasets.tsv'
        geo_path.parent.mkdir()
        make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Not Reported',
                      'related_terms': 'Homo sapiens'},
                     {'dataset_source_id': 'GSE2', 'primary_disease': 'Lung Cancer'}]).to_csv(
            geo_path, sep='\t', index=False)

        for name, value in {
            'IOTN_TAGS_CSV': str(tmp_path / 'tags.csv'),
            'IOTN_BACKUP_DIR': str(tmp_path / 'backups'),
            'IOTN_COVERAGE_REPORT': str(tmp_path / 'reports' / 'coverage.csv'),
            'IOTN_CHANGES_REPORT': str(tmp_path / 'reports' / 'changes.csv'),
            'GEO_OUTPUT_PATH': str(geo_path),
            'OUTPUT_GATHERED_DIR': str(geo_path.parent),
            'SRA_OUTPUT_PATH': str(tmp_path / 'missing_sra.tsv'),
            'SRA_OUTPUT_CURATED_CLEANED': str(tmp_path / 'missing_sra_clean.tsv'),
            'DBGAP_OUTPUT_CURATED_CLEANED': str(tmp_path / 'missing_dbgap_clean.tsv'),
            'DBGAP_OUTPUT_PATH': str(tmp_path / 'missing_dbgap.tsv'),
        }.items():
            monkeypatch.setattr(config, name, value)

        return tmp_path, geo_path

    def test_dry_run_leaves_outputs_untouched_and_reports_coverage(self, workspace):
        _, geo_path = workspace
        before = geo_path.read_bytes()

        result = apply_iotn_catalog(dry_run=True, fetch_additional=False)

        assert geo_path.read_bytes() == before
        assert len(result['changes']) > 0
        coverage = result['coverage'].set_index('dataset_source_id')
        assert coverage.at['GSE1', 'status'] == 'in_ins'
        assert coverage.at['GSE404', 'status'] == 'unresolved'
        assert coverage.at['GSE404', 'note'] == 'skipped (--skip-fetch)'
        assert coverage.at['GSE404', 'iotn_file_row'] == 3

    def test_gathers_additional_study_then_tags_backs_up_and_is_idempotent(self, workspace):
        tmp_path, geo_path = workspace
        gathered = pd.DataFrame([{'dataset_source_id': 'GSE404',
                                  'primary_disease': 'Not Reported',
                                  'related_terms': 'Mus musculus'}])

        with patch.object(iotn, 'generate_md5_hash_file') as md5, \
                patch.object(iotn, 'gather_additional_studies',
                             return_value=(gathered, {})) as gather, \
                patch.object(iotn, 'standardize_data', side_effect=lambda df, *_: df):
            result = apply_iotn_catalog()
            tagged = geo_path.read_bytes()
            second = apply_iotn_catalog()

        written = pd.read_csv(geo_path, sep='\t', dtype=str, keep_default_na=False)
        by_id = written.set_index('dataset_source_id')
        assert by_id.at['GSE1', 'primary_disease'] == 'Lung Cancer'
        assert by_id.at['GSE1', 'related_terms'] == 'Homo sapiens;ARTNet;IOTN'
        assert by_id.at['GSE404', 'primary_disease'] == 'Breast Cancer'
        assert by_id.at['GSE404', 'related_diseases'] == 'Lung Cancer'
        assert by_id.at['GSE404', 'related_terms'] == 'Mus musculus;IOTN'
        assert by_id.at['GSE404', 'funding_source'] == 'NCI'
        assert by_id.at['GSE2', 'study_links'] == ''
        assert result['final_counts']['GEO'] == 3
        assert result['coverage'].set_index('dataset_source_id').at['GSE404', 'status'] == 'added'
        assert len(list((tmp_path / 'backups').iterdir())) == 1
        assert md5.call_count == 1
        assert gather.call_args.args[:2] == ('GEO', {'GSE404'})

        # Re-running on the tagged output finds GSE404 already present
        assert second['changes'].empty
        assert geo_path.read_bytes() == tagged
