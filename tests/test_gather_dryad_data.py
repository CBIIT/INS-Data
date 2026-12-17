"""
test_gather_dryad_data.py
2026-12-03 ZD

Pytest test suite for the gather_dryad_data.py module.
"""

import json
import uuid
from unittest.mock import MagicMock, patch

import pandas as pd
import pytest

import config
from modules.gather_dryad_data import (
    DATASET_COLUMNS,
    build_dryad_dataframe,
    format_author_names,
    format_related_terms,
    gather_dryad_data,
    get_dryad_page,
    get_dryad_search_records,
    get_nci_core_projects,
    get_pmids_for_dois,
    get_primary_article_doi,
    get_study_links,
    normalize_related_link,
)
from modules.package_output_data import package_dryad_datasets


# ============================================================
# Fixtures
# ============================================================

@pytest.fixture
def dryad_record():
    """Dryad dataset record shaped like the search API response."""
    return {
        "identifier": "doi:10.5061/dryad.abc123",
        "title": "Tumor <em>in vivo</em> imaging\nof mice",
        "abstract": "<p>Imaging data.</p>\n<p>More text.</p>",
        "authors": [
            {"firstName": "Brian", "lastName": "Hunt", "order": 1},
            {"firstName": "Eric", "lastName": "Fagerberg"},
        ],
        "funders": [
            {"organization": "National Cancer Institute",
             "identifier": "https://ror.org/040gcmg81",
             "awardNumber": "5R01CA237037-05"},
            {"organization": "Mark Foundation", "awardNumber": "21-057-ELA"},
        ],
        "relatedWorks": [
            {"relationship": "software", "identifierType": "URL",
             "identifier": "https://github.com/example/repo"},
            {"relationship": "primary_article", "identifierType": "DOI",
             "identifier": "https://doi.org/10.1016/j.ccell.2025.09.005"},
        ],
        "keywords": ["T cells", "Sarcoma; Mouse", "T cells"],
        "fieldOfScience": "Biological sciences",
        "publicationDate": "2025-09-11",
    }


@pytest.fixture
def other_funder_record():
    """Record without any NCI funding."""
    return {
        "identifier": "doi:10.5061/dryad.xyz789",
        "title": "Plant virus structures",
        "abstract": "Structures.",
        "authors": [{"firstName": "Ann", "lastName": "Lee"}],
        "funders": [{"organization": "National Science Foundation",
                     "awardNumber": "R01GM123456"}],
        "publicationDate": "2024-01-02",
    }


# ============================================================
# Field formatting helpers
# ============================================================

class TestGetNciCoreProjects:
    """Tests for normalizing free-text award numbers to NCI core projects."""

    @pytest.mark.parametrize("award, expected", [
        ("5R01CA237037-05", ["R01CA237037"]),
        ("P50 CA254865-01", ["P50CA254865"]),
        ("R01CA91955", ["R01CA091955"]),
        ("R01CA111111 and P30CA222222", ["R01CA111111", "P30CA222222"]),
        ("CA214494", []),
        ("R01GM123456", []),
        ("", []),
    ])
    def test_extramural_awards(self, award, expected):
        funders = [{"organization": "National Institutes of Health",
                    "awardNumber": award}]
        assert get_nci_core_projects(funders) == expected

    def test_intramural_award_requires_nci_funder(self):
        nci = [{"organization": "National Cancer Institute",
                "awardNumber": "1ZIABC011798-07"}]
        other = [{"organization": "National Institutes of Health",
                  "awardNumber": "1ZIABC011798-07"}]
        assert get_nci_core_projects(nci) == ["ZIABC011798"]
        assert get_nci_core_projects(other) == []

    def test_duplicates_removed_and_none_handled(self):
        funders = [{"awardNumber": "R01CA111111-01"},
                   {"awardNumber": "R01CA111111-02"}]
        assert get_nci_core_projects(funders) == ["R01CA111111"]
        assert get_nci_core_projects(None) == []


class TestFormatters:
    """Tests for author, keyword and link formatting."""

    def test_authors_ordered_with_missing_order_first(self, dryad_record):
        assert format_author_names(dryad_record["authors"]) == (
            "Eric Fagerberg;Brian Hunt")

    def test_author_semicolons_do_not_break_list(self):
        authors = [{"firstName": "A;B", "lastName": "Smith"}]
        assert ";" not in format_author_names(authors)

    def test_keywords_split_on_semicolons_and_deduplicated(self, dryad_record):
        assert format_related_terms(dryad_record["keywords"]) == (
            "T cells;Sarcoma;Mouse")

    def test_primary_article_doi(self, dryad_record):
        assert get_primary_article_doi(dryad_record["relatedWorks"]) == (
            "10.1016/j.ccell.2025.09.005")
        assert get_primary_article_doi(None) == ""

    def test_study_links_primary_article_first_and_junk_skipped(self, dryad_record):
        works = dryad_record["relatedWorks"] + [
            {"relationship": "article", "identifier": "HBM25751"},
            {"relationship": "article", "identifier": ""},
        ]
        assert get_study_links(works) == (
            "https://doi.org/10.1016/j.ccell.2025.09.005;"
            "https://github.com/example/repo")

    @pytest.mark.parametrize("identifier, expected", [
        # Whitespace and trailing punctuation entered by depositors
        ("https://doi.org/10.1371/ journal.ppat.1012934",
         "https://doi.org/10.1371/journal.ppat.1012934"),
        ("https://doi.org/10.1016/j.jbc.2025.108495.",
         "https://doi.org/10.1016/j.jbc.2025.108495"),
        ("doi:10.1234/abc", "https://doi.org/10.1234/abc"),
        # Proofpoint URL Defense wrapper hides the real link
        ("https://urldefense.com/v3/__https://www.ncbi.nlm.nih.gov/geo/query/"
         "acc.cgi?acc=GSE190496__;!!LLK065n_VXAQ!g8XC0vbI$",
         "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190496"),
        ("HBM25751", None),
    ])
    def test_normalize_related_link(self, identifier, expected):
        assert normalize_related_link(identifier) == expected


# ============================================================
# Dryad API calls
# ============================================================

def _response(status=200, payload=None, headers=None):
    response = MagicMock()
    response.status_code = status
    response.headers = headers or {}
    response.json.return_value = payload
    return response


class TestGetDryadPage:
    """Tests for requests with retries."""

    def test_retries_rate_limit_then_succeeds(self):
        responses = [_response(429, headers={"Retry-After": "7"}),
                     _response(200, {"total": 1})]
        with patch("modules.gather_dryad_data.requests.get",
                   side_effect=responses) as mock_get, \
             patch("modules.gather_dryad_data.time.sleep") as mock_sleep:
            result = get_dryad_page("https://example.org/api")

        assert result == {"total": 1}
        assert mock_get.call_count == 2
        assert all(call.kwargs["headers"]["User-Agent"] == config.DRYAD_USER_AGENT
                   for call in mock_get.call_args_list)
        mock_sleep.assert_called_once_with(7)

    def test_raises_after_persistent_server_errors(self):
        with patch("modules.gather_dryad_data.requests.get",
                   return_value=_response(503)), \
             patch("modules.gather_dryad_data.time.sleep"):
            with pytest.raises(RuntimeError, match="failed after 5 attempts"):
                get_dryad_page("https://example.org/api")


class TestGetDryadSearchRecords:
    """Tests for paging through search results."""

    def test_follows_next_links_and_deduplicates(self, dryad_record,
                                                 other_funder_record):
        pages = [
            {"total": 2, "_embedded": {"stash:datasets": [dryad_record]},
             "_links": {"next": {"href": "/api/v2/search?page=2"}}},
            # A record repeated across pages after results shifted
            {"total": 2, "_embedded": {"stash:datasets": [dryad_record,
                                                          other_funder_record]},
             "_links": {}},
        ]
        with patch("modules.gather_dryad_data.get_dryad_page",
                   side_effect=pages) as mock_page, \
             patch("modules.gather_dryad_data.time.sleep"):
            records = get_dryad_search_records(config.DRYAD_ORG_ROR, "Cancer", 100)

        assert [r["identifier"] for r in records] == [
            "doi:10.5061/dryad.abc123", "doi:10.5061/dryad.xyz789"]
        assert mock_page.call_args_list[1].args[0] == (
            "https://datadryad.org/api/v2/search?page=2")


# ============================================================
# PMID mapping
# ============================================================

class TestGetPmidsForDois:
    """Tests for mapping DOIs to PMIDs."""

    def test_keeps_only_unique_matches_and_reuses_checkpoint(self, tmp_path):
        path = str(tmp_path / "pmids.csv")
        matches = {"10.1/one": ["111"], "10.1/none": [], "10.1/many": ["1", "2"]}

        with patch("modules.gather_dryad_data.get_pmid_for_doi",
                   side_effect=lambda doi: matches[doi]), \
             patch("modules.gather_dryad_data.time.sleep"):
            result = get_pmids_for_dois(list(matches), path)
        assert result == {"10.1/one": "111", "10.1/none": "", "10.1/many": ""}

        # Second run searches only the new DOI
        matches["10.1/new"] = ["222"]
        with patch("modules.gather_dryad_data.get_pmid_for_doi",
                   side_effect=lambda doi: matches[doi]) as mock_search, \
             patch("modules.gather_dryad_data.time.sleep"):
            result = get_pmids_for_dois(list(matches), path)
        mock_search.assert_called_once_with("10.1/new")
        assert result["10.1/new"] == "222"

    def test_failed_search_is_not_checkpointed(self, tmp_path):
        path = str(tmp_path / "pmids.csv")
        with patch("modules.gather_dryad_data.get_pmid_for_doi",
                   side_effect=RuntimeError("boom")), \
             patch("modules.gather_dryad_data.time.sleep"):
            result = get_pmids_for_dois(["10.1/one"], path)
        assert result == {}
        assert "10.1/one" not in pd.read_csv(path, dtype=str)["doi"].tolist()


# ============================================================
# Mapping to the INS data model
# ============================================================

class TestBuildDryadDataframe:
    """Tests for mapping Dryad records to INS dataset columns."""

    def test_maps_fields(self, dryad_record):
        df = build_dryad_dataframe(
            [dryad_record], {"10.1016/j.ccell.2025.09.005": "41043437"},
            program_ids=["omf"], docs=["DCB"])
        row = df.iloc[0]

        assert list(df.columns[:len(DATASET_COLUMNS)]) == DATASET_COLUMNS
        assert row["type"] == "dryad_dataset"
        assert row["dataset_source_repo"] == "Dryad"
        assert row["dataset_source_id"] == "10.5061/dryad.abc123"
        assert row["dataset_source_url"] == (
            "https://datadryad.org/dataset/doi:10.5061/dryad.abc123")
        assert row["dataset_title"] == "Tumor <em>in vivo</em> imaging of mice"
        assert row["description"] == "<p>Imaging data.</p> <p>More text.</p>"
        assert row["PI_name"] == "Eric Fagerberg;Brian Hunt"
        assert row["funding_source"] == "R01CA237037"
        assert row["dataset_pmid"] == "41043437"
        assert row["dataset_doc"] == "DCB"
        assert row["release_date"] == "2025-09-11"
        # Dryad's field of science is not a study type
        assert row["study_type"] == ""
        assert row["primary_disease"] == "Not Reported"
        assert row["related_terms"] == "T cells;Sarcoma;Mouse"
        assert row["nci_funded"]
        assert row["limitations_for_reuse"] == ""

    def test_uuid_is_deterministic(self, dryad_record):
        first = build_dryad_dataframe([dryad_record]).iloc[0]["dataset_uuid"]
        second = build_dryad_dataframe([dryad_record]).iloc[0]["dataset_uuid"]
        expected = uuid.uuid5(
            uuid.UUID("12345678-1234-5678-1234-567812345678"),
            "Dryad||10.5061/dryad.abc123")
        assert first == second == expected

    def test_sparse_record_gets_blank_values(self, other_funder_record):
        row = build_dryad_dataframe([other_funder_record]).iloc[0]
        assert row["funding_source"] == ""
        assert row["study_type"] == ""
        assert row["dataset_pmid"] == ""
        assert row["study_links"] == ""
        assert not row["nci_funded"]


# ============================================================
# gather_dryad_data (integration)
# ============================================================

class TestGatherDryadData:
    """Integration tests for the main gather_dryad_data function."""

    @pytest.fixture
    def dryad_config(self, tmp_path):
        paths = {
            "DRYAD_INTERMED_DIR": str(tmp_path) + "/",
            "DRYAD_RAW_JSON_PATH": str(tmp_path / "raw.json"),
            "DRYAD_PMID_MAPPING_PATH": str(tmp_path / "pmids.csv"),
            "DRYAD_INTERMED_CSV": str(tmp_path / "dryad_datasets.csv"),
            "PROJECTS_INTERMED_PATH": str(tmp_path / "missing_project.csv"),
            "PROGRAMS_INTERMED_PATH": str(tmp_path / "missing_program.csv"),
        }
        with patch.multiple(config, **paths):
            yield paths

    def test_reuses_raw_json_without_api_call(self, dryad_config, dryad_record,
                                              other_funder_record):
        with open(dryad_config["DRYAD_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump([dryad_record, other_funder_record], f)

        with patch("modules.gather_dryad_data.get_dryad_search_records") as mock_api, \
             patch("modules.gather_dryad_data.get_pmid_for_doi",
                   return_value=["41043437"]), \
             patch("modules.gather_dryad_data.time.sleep"):
            df = gather_dryad_data()

        mock_api.assert_not_called()
        saved = pd.read_csv(dryad_config["DRYAD_INTERMED_CSV"], dtype=str,
                            keep_default_na=False)
        assert len(df) == len(saved) == 2
        assert saved.loc[0, "dataset_pmid"] == "41043437"
        # DOC mapping skipped gracefully when project/program files are missing
        assert (saved["dataset_doc"] == "").all()

    def test_maps_docs_from_csvs_in_dataset_order(self, dryad_config,
                                                 dryad_record):
        """Map shared programs and DOCs without shifting unmatched dataset rows."""
        pd.DataFrame({
            "project_id": ["P50CA254865", "R01CA237037", "R01CA237037"],
            "program.program_id": ["gamma", "beta", "alpha"],
        }).to_csv(dryad_config["PROJECTS_INTERMED_PATH"], index=False)
        pd.DataFrame({
            "program_id": ["beta", "gamma", "alpha"],
            "doc": ["DCTD;DCP", "CCR", "DCB;DCTD"],
        }).to_csv(dryad_config["PROGRAMS_INTERMED_PATH"], index=False)

        records = [
            {
                **dryad_record,
                "identifier": identifier,
                "funders": [{"organization": "National Cancer Institute",
                             "awardNumber": award}],
            }
            for identifier, award in [
                ("doi:10.5061/dryad.abc123", "5R01CA237037-05"),
                ("doi:10.5061/dryad.unmatched", "R01CA999999"),
                ("doi:10.5061/dryad.mapped", "P50CA254865"),
            ]
        ]
        with open(dryad_config["DRYAD_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump(records, f)

        with patch("modules.gather_dryad_data.get_dryad_search_records",
                   side_effect=AssertionError("Unexpected Dryad API request")), \
             patch("modules.gather_dryad_data.get_pmids_for_dois",
                   return_value={}):
            df = gather_dryad_data()

        columns = ["dataset_source_id", "program_id", "dataset_doc"]
        expected = [
            ["10.5061/dryad.abc123", "alpha;beta", "DCB;DCP;DCTD"],
            ["10.5061/dryad.unmatched", "", ""],
            ["10.5061/dryad.mapped", "gamma", "CCR"],
        ]
        assert df[columns].values.tolist() == expected

        saved = pd.read_csv(dryad_config["DRYAD_INTERMED_CSV"], dtype=str,
                            keep_default_na=False)
        assert saved[columns].values.tolist() == expected

    def test_nci_funded_only_filter(self, dryad_config, dryad_record,
                                    other_funder_record):
        with open(dryad_config["DRYAD_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump([dryad_record, other_funder_record], f)

        with patch.object(config, "DRYAD_NCI_FUNDED_ONLY", True), \
             patch("modules.gather_dryad_data.get_pmid_for_doi", return_value=[]), \
             patch("modules.gather_dryad_data.time.sleep"):
            df = gather_dryad_data()

        assert df["dataset_source_id"].tolist() == ["10.5061/dryad.abc123"]

    def test_packaged_output(self, dryad_record, tmp_path):
        """Dryad records pass through packaging as INS dataset nodes."""
        df = build_dryad_dataframe([dryad_record])
        output_path = str(tmp_path / "dryad_datasets.tsv")

        with patch.object(config, "DRYAD_OUTPUT_PATH", output_path):
            package_dryad_datasets(df, config.COLUMN_CONFIGS)

        packaged = pd.read_csv(output_path, sep="\t", dtype=str,
                               keep_default_na=False)
        assert packaged.loc[0, "type"] == "dataset"
        # HTML is removed from titles but kept in descriptions
        assert packaged.loc[0, "dataset_title"] == "Tumor in vivo imaging of mice"
        assert packaged.loc[0, "description"].startswith("<p>")
        assert "nci_funded" not in packaged.columns


# ============================================================
# Live API smoke tests — run by default, excluded in CI with -m "not live_api"
# ============================================================

@pytest.mark.live_api
@pytest.mark.xfail(reason="Live Dryad API — may be slow or unavailable",
                   raises=AssertionError)
class TestDryadApiLive:
    """Live smoke tests for the Dryad search API.
    Excluded in CI with -m "not live_api". To skip locally, use the same flag.
    """

    def test_search_returns_expected_structure(self):
        """Verify the search endpoint returns datasets with the fields used 
        for mapping."""
        page = get_dryad_page(config.DRYAD_API_URL, {
            "org": config.DRYAD_ORG_ROR, "q": config.DRYAD_SEARCH_TERM,
            "per_page": 2})

        assert page.get("total", 0) > 0
        records = page["_embedded"]["stash:datasets"]
        assert len(records) == 2
        for field in ("identifier", "title", "authors", "abstract", 
                      "publicationDate"):
            assert field in records[0]
