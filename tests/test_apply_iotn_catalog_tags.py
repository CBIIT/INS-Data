"""
test_apply_iotn_catalog_tags.py

Pytest test suite for apply_iotn_catalog_tags.py and preserve_iotn_overlay.py.
"""

from pathlib import Path

import pandas as pd
import pytest
from unittest.mock import patch

import config
from modules import preserve_iotn_overlay as iotn
from modules import apply_iotn_catalog_tags as application
from modules.preserve_iotn_overlay import (
    append_delimited,
    compose_frames,
    apply_tags,
    find_missing_siblings,
    find_unknown_diseases,
    normalize_id,
)
from modules.apply_iotn_catalog_tags import plain_value


TAG_COLUMNS = ['dataset_source_repo', 'dataset_source_id', 'related_terms',
               'primary_disease', 'related_diseases', 'assay_method']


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
               'related_terms', 'study_links', 'funding_source', 'assay_method',
               'dataset_uuid', 'dataset_source_repo', 'type', 'dataset_source_url']
    defaults = {'type': 'dataset', 'dataset_source_url': 'https://example.org/study'}
    return pd.DataFrame([{c: r.get(c, defaults.get(c, '')) for c in columns} for r in rows])


def read_iotn_tags(path):
    return iotn.validate_iotn_tags(
        pd.read_csv(path, dtype=str, keep_default_na=False), path)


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
        pd.DataFrame({
            col: ['GEO' if col == 'dataset_source_repo' else
                  'GSE1' if col == 'dataset_source_id' else '']
            for col in TAG_COLUMNS if col != 'assay_method'
        }).to_csv(path, index=False)

        with pytest.raises(ValueError, match='assay_method'):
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

        assert find_unknown_diseases(tags, frames) == ['Skin Carcinoma']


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

    def test_geo_without_disease_gets_diseases_program_labels_and_assay(self):
        source_link = 'https://ftp.ncbi.nlm.nih.gov/geo/GSE1/'
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Not Reported',
                           'related_terms': 'Homo sapiens', 'study_links': source_link,
                           'assay_method': 'Expression profiling by high throughput sequencing'}])
        tags = tag('GEO', 'GSE1', 'ARTNet;IOTN', 'Lung Cancer', 'Breast Cancer', file_row=7,
                   assay_method='scRNA-Seq')

        changes = apply_tags(df, 'GEO', tags)

        row = df.iloc[0]
        assert row['primary_disease'] == 'Lung Cancer'
        assert row['related_diseases'] == 'Breast Cancer'
        assert row['related_terms'] == (
            'Homo sapiens;NCI Program Name: ARTNet;NCI Program Name: IOTN')
        assert row['assay_method'] == 'scRNA-Seq'
        assert row['study_links'] == source_link
        assert {c['field'] for c in changes} == {
            'primary_disease', 'related_diseases', 'related_terms', 'assay_method'}
        assert {c['iotn_file_row'] for c in changes} == {7}

    def test_existing_sra_diseases_are_kept_but_program_and_assay_are_applied(self):
        source_link = 'https://example.org/source'
        df = make_output([{'dataset_source_id': 'SRP1', 'primary_disease': 'Leukemias',
                           'related_diseases': 'Existing related disease',
                           'related_terms': 'Homo sapiens', 'study_links': source_link,
                           'assay_method': 'Source assay'}])

        apply_tags(df, 'SRA', tag('SRA', 'SRP1', 'ARTNet', 'Lung Cancer',
                                  'Breast Cancer', assay_method='scRNA-Seq'))

        assert df.at[0, 'primary_disease'] == 'Leukemias'
        assert df.at[0, 'related_diseases'] == 'Existing related disease'
        assert df.at[0, 'related_terms'] == 'Homo sapiens;NCI Program Name: ARTNet'
        assert df.at[0, 'assay_method'] == 'scRNA-Seq'
        assert df.at[0, 'study_links'] == source_link

    def test_dbgap_diseases_are_never_touched_but_assay_is_replaced(self):
        df = make_output([{'dataset_source_id': 'phs000001', 'primary_disease': 'Not Reported',
                           'assay_method': 'SNP Genotypes (Array)'}])

        apply_tags(df, 'dbGaP', tag('dbGaP', 'phs000001', 'DRSN;IOTN', 'Lung Cancer',
                                    assay_method='WES; RNA-Seq'))

        assert df.at[0, 'primary_disease'] == 'Not Reported'
        assert df.at[0, 'related_diseases'] == ''
        assert df.at[0, 'related_terms'] == 'NCI Program Name: DRSN;NCI Program Name: IOTN'
        assert df.at[0, 'assay_method'] == 'WES; RNA-Seq'

    def test_blank_terms_and_assay_leave_source_values_and_links_alone(self):
        df = make_output([{'dataset_source_id': 'GSE1', 'primary_disease': 'Breast Cancer',
                           'related_terms': 'Mus musculus', 'assay_method': 'Source assay'}])

        assert apply_tags(df, 'GEO', tag('GEO', 'GSE1')) == []

        assert df.at[0, 'related_terms'] == 'Mus musculus'
        assert df.at[0, 'assay_method'] == 'Source assay'
        assert df.at[0, 'study_links'] == ''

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
        cache_path = intermediate / 'iotn_overlay.tsv'
        pd.DataFrame([{'accession': 'phs000001', 'name': 'Cached study',
                       'dataset_uuid': '00000000-0000-0000-0000-000000000001',
                       'dataset_source_repo': 'dbGaP'}]).to_csv(cache_path, index=False)
        input_path = tmp_path / 'download.csv'
        pd.DataFrame([
            {col: (accession if col == 'accession' else '')
             for col in application.DBGAP_CSV_REQUIRED_COLS}
            for accession in ['phs000002.v1.p1', 'phs000099.v1.p1']
        ]).to_csv(input_path, index=False)
        reports = tmp_path / 'reports'
        reports.mkdir()
        for name, path in {
            'IOTN_ADDITIONAL_DBGAP_CSV': input_path,
            'IOTN_INTERMED_DIR': intermediate,
            'IOTN_OVERLAY_PATH': cache_path,
            'IOTN_DBGAP_API_ERRORS': reports / 'metadata_errors.csv',
            'IOTN_DBGAP_SSTR_ERRORS': reports / 'sstr_errors.csv',
        }.items():
            monkeypatch.setattr(config, name, str(path))
        return intermediate, cache_path

    def test_filters_download_and_retains_jsons_without_editing_overlay(self, workspace):
        intermediate, cache_path = workspace
        scratch_paths = []

        def gather(input_csv, **paths):
            download = pd.read_csv(input_csv, keep_default_na=False)
            assert download.accession.tolist() == ['phs000002.v1.p1']
            scratch_paths.extend(Path(p) for p in [
                input_csv, paths['output_path']])
            assert Path(paths['meta_path']) == intermediate / 'dbgap_study_metadata.json'
            assert Path(paths['sstr_path']) == intermediate / 'dbgap_sstr.json'
            Path(paths['meta_path']).write_text('{}')
            Path(paths['sstr_path']).write_text('{}')
            pd.DataFrame([{'accession': 'phs000002', 'name': 'Additional study',
                           'description': 'Study description', 'dataset_source_repo': 'dbGaP',
                           'dataset_uuid': '00000000-0000-0000-0000-000000000002'}]).to_csv(
                               paths['output_path'], index=False)

        before = cache_path.read_bytes()
        with patch.object(application, 'gather_dbgap_data', side_effect=gather) as fetch:
            rows, reasons = application.gather_additional_dbgap_rows(
                {'phs000002', 'phs000003'})

        assert set(rows.accession) == {'phs000002'}
        assert set(reasons) == {'phs000003'}
        assert 'not in' in reasons['phs000003']
        assert fetch.call_count == 1
        assert all(not p.exists() for p in scratch_paths)
        assert (intermediate / 'dbgap_study_metadata.json').read_text() == '{}'
        assert (intermediate / 'dbgap_sstr.json').read_text() == '{}'
        assert {p.name for p in intermediate.iterdir()} == {
            'iotn_overlay.tsv', 'dbgap_study_metadata.json', 'dbgap_sstr.json'}
        assert cache_path.read_bytes() == before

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

        with patch.object(application, 'gather_dbgap_data', side_effect=fail):
            with pytest.raises(RuntimeError, match='dbGaP fetch failed'):
                application.gather_additional_dbgap_rows({'phs000002'})

        assert all(not path.exists() for path in scratch_dirs)
        assert cache_path.read_bytes() == before
        assert (intermediate / 'dbgap_study_metadata.json').read_text() == '{}'
        assert (intermediate / 'dbgap_sstr.json').read_text() == '{}'
        assert {p.name for p in intermediate.iterdir()} == {
            'iotn_overlay.tsv', 'dbgap_study_metadata.json', 'dbgap_sstr.json'}
        assert 'phs000002,failed' in Path(config.IOTN_DBGAP_API_ERRORS).read_text()


class TestOfflineComposition:

    def test_unrelated_source_id_and_metadata_are_not_normalized_by_iotn(self):
        base = make_output([{'dataset_source_id': 'gse999', 'dataset_uuid': 'normal-uuid',
                             'related_terms': 'Source term', 'study_links': 'https://example.org/'}])
        result = compose_frames({'GEO': base}, {}, {})
        pd.testing.assert_frame_equal(result['frames']['GEO'], base)

    def test_normal_metadata_wins_but_supplemental_identity_survives_takeover(self):
        base = make_output([{'dataset_source_id': 'GSE1', 'dataset_uuid': 'normal-uuid',
                             'primary_disease': 'Lung Cancer', 'funding_source': 'Normal funding',
                             'assay_method': 'Normal assay'}])
        cached = make_output([{'dataset_source_id': 'GSE1', 'dataset_uuid': 'published-uuid',
                               'primary_disease': 'Breast Cancer', 'funding_source': 'Old funding',
                               'type': '', 'dataset_source_url': ''}])
        tags = tag('GEO', 'GSE1', 'IOTN', 'Breast Cancer')

        result = compose_frames({'GEO': base}, tags, {'GEO': cached})
        row = result['frames']['GEO'].iloc[0]
        assert len(result['frames']['GEO']) == 1
        assert row['dataset_uuid'] == 'published-uuid'
        assert row['primary_disease'] == 'Lung Cancer'
        assert row['funding_source'] == 'Normal funding'
        assert row['type'] == 'dataset'
        assert row['dataset_source_url'] == 'https://example.org/study'
        assert row['assay_method'] == 'Normal assay'
        assert result['coverage'].iloc[0]['status'] == 'in_ins'
        assert base.iloc[0]['dataset_uuid'] == 'normal-uuid'

    def test_fresh_rebuild_retracts_tags_and_additional_records(self):
        base = make_output([{'dataset_source_id': 'GSE1', 'dataset_uuid': 'normal-uuid'}])
        cached = make_output([{'dataset_source_id': 'GSE404', 'dataset_uuid': 'supplement-uuid',
                               'assay_method': 'Source assay'}])
        tags = {**tag('GEO', 'GSE1', 'ARTNet;IOTN', 'Lung Cancer'),
                **tag('GEO', 'GSE404', 'IOTN', 'Breast Cancer', assay_method='RNA-Seq')}
        first = compose_frames({'GEO': base}, tags, {'GEO': cached})
        assert first['frames']['GEO'].iloc[1]['assay_method'] == 'RNA-Seq'
        assert cached.iloc[0]['assay_method'] == 'Source assay'

        revised = compose_frames(
            {'GEO': base}, tag('GEO', 'GSE1', 'DRSN;IOTN', 'Breast Cancer'),
            {'GEO': cached})
        assert revised['frames']['GEO'].dataset_source_id.tolist() == ['GSE1']
        assert revised['frames']['GEO'].iloc[0]['related_terms'] == (
            'NCI Program Name: DRSN;NCI Program Name: IOTN')
        assert revised['frames']['GEO'].iloc[0]['primary_disease'] == 'Breast Cancer'
        removed = compose_frames({'GEO': base}, {}, {'GEO': cached})
        pd.testing.assert_frame_equal(removed['frames']['GEO'], base)

    def test_missing_study_is_reported_and_inactive_source_is_not_required(self):
        base = make_output([{'dataset_source_id': 'GSE1', 'dataset_uuid': 'normal-uuid'}])
        tags = {**tag('GEO', 'GSE404'), **tag('SRA', 'SRP2')}
        result = compose_frames({'GEO': base}, tags, {})
        assert result['missing'] == ['GEO GSE404']
        assert result['coverage'].iloc[0]['status'] == 'unresolved'
        result = compose_frames({'GEO': base}, tag('SRA', 'SRP2'), {})
        assert result['coverage'].iloc[0]['status'] == 'not_packaged'
        pd.testing.assert_frame_equal(result['frames']['GEO'], base)


class TestOverlayStorage:

    @pytest.mark.parametrize('fault', ['uuid', 'duplicate', 'title', 'assay_method'])
    def test_invalid_overlay_cannot_replace_saved_metadata(self, tmp_path, monkeypatch, fault):
        path = tmp_path / 'iotn_overlay.tsv'
        monkeypatch.setattr(config, 'IOTN_OVERLAY_PATH', str(path))
        row = {col: '' for col in config.COLUMN_CONFIGS['geo_dataset']['keep_and_rename'].values()}
        row.update(dataset_source_id='GSE1', dataset_source_repo='GEO',
                   dataset_uuid='00000000-0000-0000-0000-000000000001',
                   dataset_title='Study', description='Description')
        previous = pd.DataFrame([row])
        application.save_overlay(previous)
        before = path.read_bytes()
        invalid = previous.copy()
        if fault == 'uuid':
            invalid['dataset_uuid'] = 'invalid'
        elif fault == 'duplicate':
            invalid = pd.concat([invalid, invalid], ignore_index=True)
        elif fault == 'assay_method':
            invalid = invalid.drop(columns='assay_method')
        else:
            invalid['dataset_title'] = ''
        with pytest.raises(ValueError):
            application.save_overlay(invalid)
        assert path.read_bytes() == before

    @pytest.mark.parametrize('field', ['type', 'dataset_source_url'])
    @pytest.mark.parametrize('appended', [True, False])
    def test_requires_nonblank_final_fields_only_for_involved_rows(self, field, appended):
        source = make_output([{'dataset_source_id': 'GSE1', 'dataset_uuid': 'one', field: ''}])
        invalid = make_output([{'dataset_source_id': 'GSE2', 'dataset_uuid': 'two', field: '  '}])
        tags = tag('GEO', 'GSE2')
        with pytest.raises(ValueError, match=rf'{field}.*GEO.*GSE2'):
            compose_frames({'GEO': source if appended else pd.concat([source, invalid], ignore_index=True)},
                           tags, {'GEO': invalid} if appended else {})
        assert compose_frames({'GEO': source}, {}, {})['missing'] == []

    def test_interrupted_serialization_does_not_replace_live_tsv(self, tmp_path, monkeypatch):
        live = tmp_path / 'geo.tsv'
        live.write_bytes(b'previous complete TSV')

        def partial_write(frame, path, **kwargs):
            Path(path).write_bytes(b'partial')
            raise OSError('disk full')

        monkeypatch.setattr(pd.DataFrame, 'to_csv', partial_write)
        with pytest.raises(OSError, match='disk full'):
            iotn.write_dataset(pd.DataFrame(), str(live), None)
        assert live.read_bytes() == b'previous complete TSV'
        assert list(tmp_path.iterdir()) == [live]

    def test_locked_second_report_restores_first_report(self, tmp_path, monkeypatch):
        first, second = [tmp_path / name for name in ('coverage.csv', 'changes.csv')]
        for path in [first, second]:
            path.write_bytes(b'last successful run')
        replace = iotn.os.replace

        def lock_second(src, dest):
            if dest == second:
                raise PermissionError('report locked')
            replace(src, dest)

        monkeypatch.setattr(iotn.os, 'replace', lock_second)
        with pytest.raises(PermissionError, match='locked'):
            with iotn.staged_outputs([first, second]) as staged:
                for path in staged.values():
                    Path(path).write_bytes(b'new run')
        assert first.read_bytes() == second.read_bytes() == b'last successful run'
