"""
test_gather_vivli_data.py
2026-12-10 ZD

Pytest test suite for the gather_vivli_data.py module.
"""

import uuid
from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

import config as ins_config
import modules.package_output_data as package_module
from modules.gather_vivli_data import (
    gather_vivli_data,
    parse_eligible_ages,
    split_vivli_list,
)


# ============================================================
# Fixtures
# ============================================================

@pytest.fixture
def workspace(tmp_path, monkeypatch):
    """Redirect all data and report paths in config to a temp directory."""
    for name, value in vars(ins_config).copy().items():
        if isinstance(value, str) and value.startswith(('data/', 'reports/')):
            monkeypatch.setattr(ins_config, name, str(tmp_path / value))
    Path(ins_config.OUTPUT_GATHERED_DIR).mkdir(parents=True)


@pytest.fixture
def raw_rows():
    """Two rows matching the Vivli search results CSV export."""
    row = {
        'NCTID': 'NCT00002968', 'Sponsor Protocol Id': 'E5294',
        'Title': 'Adjuvant Immunotherapy Trial', 'Acronym': '',
        'Condition or Disease': 'Anemia, Aplastic,Colon Cancer',
        'Intervention/Treatment': 'diet, fat-restricted,edrecolomab',
        'Therapeutic Area': 'Oncology', 'Phase': 'Phase3',
        'Number Enrolled': '2100', 'Contributor': 'Project Data Sphere',
        'Lead Sponsor Agency': 'National Cancer Institute (NCI)', 'Funder': '',
        'Data Accessibility': 'Data available only in secure research environment',
        'Data Availability': 'Data to be prepared and loaded to platform after request approval',
        'Primary Registry URL': 'https://ClinicalTrials.gov/show/NCT00002968',
        'URL to Request Study from Sponsor': 'https://www.projectdatasphere.org/content/138',
        'Other Resources for Study': 'https://www.projectdatasphere.org/content/138',
        'Primary DOI': 'https://doi.org/10.25934/00003909',
        'Brief Summary': 'Randomized phase III trial.\nSecond line.',
        'Additional Information': '',
        'Ages Eligible For Study': '18 Years and older',
        'Sexes Eligible For Study': 'All', 'Accepts Healthy Volunteers': 'No',
        'Locations': 'United States', 'Public Disclosures': '',
        'VivliURL': 'https://search.vivli.org/studyDetails/fromSearch/abc',
        'Study Posted Date': '2019-05-07',
    }
    cohort = dict(row, NCTID='NCT00341705', Phase='None', **{
        'Number Enrolled': '0', 'Ages Eligible For Study': '21 Years and younger',
        'Additional Information': (
            'This study cannot be shared with institutions located in or '
            'in affiliation with countries of concern.'),
        'Other Resources for Study': '',
        'VivliURL': 'https://search.vivli.org/studyDetails/fromSearch/def'})
    return [row, cohort]


@pytest.fixture
def raw_csv(workspace, raw_rows):
    """Write the raw rows to the configured Vivli input path."""
    path = Path(ins_config.VIVLI_INPUT_CSV)
    path.parent.mkdir(parents=True)
    pd.DataFrame(raw_rows).to_csv(path, index=False)
    return path


# ============================================================
# Helpers
# ============================================================

class TestSplitVivliList:

    def test_keeps_items_containing_comma_space(self):
        assert split_vivli_list('Anemia, Aplastic,Leukemia,Lymphoma, B-Cell') == (
            'Anemia, Aplastic;Leukemia;Lymphoma, B-Cell')

    def test_drops_blanks_and_duplicates(self):
        assert split_vivli_list('a,,b,a,') == 'a;b'
        assert split_vivli_list('') == ''


class TestParseEligibleAges:

    @pytest.mark.parametrize('value, expected', [
        ('18 Years to 60 Years', (18, 60)),
        ('1 Year to 55 Years', (1, 55)),
        ('18 Years and older', (18, None)),
        ('70 Years and younger', (None, 70)),
        ('', (None, None)),
    ])
    def test_parses_year_bounds(self, value, expected):
        assert parse_eligible_ages(value) == expected

    def test_unrecognized_value_warns(self, capsys):
        assert parse_eligible_ages('6 Months to 18 Years') == (None, None)
        assert 'Unrecognized Ages Eligible' in capsys.readouterr().out


# ============================================================
# gather_vivli_data (integration)
# ============================================================

class TestGatherVivliData:

    def test_maps_vivli_fields(self, raw_csv):
        gather_vivli_data()

        result = pd.read_csv(ins_config.VIVLI_INTERMED_CSV, dtype=str,
                             keep_default_na=False)
        trial, cohort = result.iloc[0], result.iloc[1]

        namespace = uuid.UUID('12345678-1234-5678-1234-567812345678')
        assert trial['dataset_uuid'] == str(uuid.uuid5(namespace, 'Vivli||NCT00002968'))
        assert trial['dataset_source_repo'] == 'Vivli'
        assert trial['dataset_source_url'].endswith('/fromSearch/abc')
        assert trial['description'] == 'Randomized phase III trial. Second line.'
        assert trial['funding_source'] == 'National Cancer Institute (NCI)'
        assert trial['study_links'] == (
            'https://doi.org/10.25934/00003909;'
            'https://ClinicalTrials.gov/show/NCT00002968;'
            'https://www.projectdatasphere.org/content/138')
        assert trial['related_diseases'] == 'Anemia, Aplastic;Colon Cancer'
        assert trial['related_terms'] == 'diet, fat-restricted;edrecolomab'
        assert trial['primary_disease'] == 'Not Reported'
        assert trial['limitations_for_reuse'] == (
            'Data available only in secure research environment')
        assert cohort['limitations_for_reuse'] == (
            'Data available only in secure research environment '
            'This study cannot be shared with institutions located in or '
            'in affiliation with countries of concern.')
        assert (trial['study_type'], cohort['study_type']) == ('Clinical Trial', '')
        assert (trial['participant_count'], cohort['participant_count']) == ('2100', '')
        assert (trial['dataset_minimum_age_at_baseline'],
                trial['dataset_maximum_age_at_baseline']) == ('18', '')
        assert (cohort['dataset_minimum_age_at_baseline'],
                cohort['dataset_maximum_age_at_baseline']) == ('', '21')

    def test_intermediate_packages_into_ins_tsv(self, raw_csv):
        gather_vivli_data()

        with patch.object(package_module, 'run_output_character_qa',
                          wraps=package_module.run_output_character_qa) as qa, \
                patch.object(package_module, 'preserve_iotn_overlay'), \
                patch('socket.socket.connect',
                      side_effect=AssertionError('Network in packaging')):
            package_module.package_output_data()

        output_path = Path(ins_config.VIVLI_OUTPUT_PATH)
        saved = pd.read_csv(output_path, sep='\t', dtype=str, keep_default_na=False)
        assert list(saved.columns) == list(
            ins_config.COLUMN_CONFIGS['vivli_dataset']['keep_and_rename'].values())
        assert saved['type'].tolist() == ['dataset', 'dataset']
        assert saved['participant_count'].tolist() == ['2100', '']
        assert saved['dataset_minimum_age_at_baseline'].tolist() == ['18', '']
        assert 'countries of concern' in saved.iloc[1]['limitations_for_reuse']
        assert qa.call_args.args[0] == [('vivli_dataset', str(output_path))]
