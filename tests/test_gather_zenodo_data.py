"""
test_gather_zenodo_data.py
2026-12-08 ZD

Pytest test suite for the gather_zenodo_data.py module.
"""

import json
import uuid
from unittest.mock import MagicMock, patch

import pandas as pd
import pytest
import requests

import config
from modules.gather_zenodo_data import (
    DATASET_COLUMNS,
    NO_DESCRIPTION,
    build_zenodo_dataframe,
    build_zenodo_session,
    format_creator_names,
    format_description,
    format_limitations,
    format_related_terms,
    gather_zenodo_data,
    get_nci_core_projects,
    get_pmids_for_dois,
    get_publication_ids,
    get_study_links,
    get_zenodo_page,
    get_zenodo_search_records,
    is_nci_affiliated,
    is_nci_name,
    normalize_related_link,
    wait_for_rate_limit,
)
from modules.package_output_data import package_zenodo_datasets


# ============================================================
# Fixtures
# ============================================================

@pytest.fixture
def zenodo_record():
    """Zenodo dataset record shaped like the InvenioRDM JSON API response."""
    return {
        "id": "17000001",
        "parent": {"id": "17000000",
                   "communities": {"entries": [{"slug": "nci-idc"}]}},
        "pids": {"doi": {"identifier": "10.5281/zenodo.17000001",
                         "provider": "datacite"}},
        "links": {"self_html": "https://zenodo.org/records/17000001"},
        "access": {"status": "restricted", "files": "restricted",
                   "embargo": {"active": False, "until": None}},
        "metadata": {
            "title": "Tumor <em>imaging</em>\ncollection",
            "description": ("<p>Imaging data from the Caf\u00e9 study.</p>\n"
                            "<p>Don't <script>alert(1)</script>miss "
                            "<a href=\"/records/1\" onclick=\"x()\">this</a>.</p>"),
            "publication_date": "2025-06",
            "creators": [
                {"person_or_org": {"type": "personal", "name": "Hunt, Brian",
                                   "given_name": "Brian", "family_name": "Hunt"},
                 "affiliations": [{"id": "040gcmg81",
                                   "name": "National Cancer Institute"}]},
                # Zenodo sometimes stores a full name only in family_name
                {"person_or_org": {"type": "personal", "name": "Eric Fagerberg",
                                   "family_name": "Eric Fagerberg"}},
                {"person_or_org": {"type": "organizational",
                                   "name": "Imaging Data Commons; NCI"}},
            ],
            "rights": [{"id": "cc-by-4.0",
                        "title": {"en": "Creative Commons Attribution 4.0 International"}}],
            "funding": [
                {"funder": {"id": "040gcmg81", "name": "National Cancer Institute"},
                 "award": {"number": "5R01CA237037-05"}},
                {"funder": {"name": "Mark Foundation"},
                 "award": {"number": "21-057-ELA"}},
            ],
            "subjects": [{"subject": "T cells"}, {"subject": "Sarcoma; Mouse"},
                         {"subject": "T cells"}],
            "related_identifiers": [
                {"identifier": "https://github.com/example/repo", "scheme": "url",
                 "relation_type": {"id": "issupplementedby"}},
                {"identifier": "10.5281/zenodo.16000000", "scheme": "doi",
                 "relation_type": {"id": "isnewversionof"}},
                {"identifier": "10.1016/j.ccell.2025.09.005", "scheme": "doi",
                 "relation_type": {"id": "issupplementto"},
                 "resource_type": {"id": "publication-article"}},
                {"identifier": "41043437", "scheme": "pmid",
                 "relation_type": {"id": "isdescribedby"}},
                # A dataset citing this one is linked but is not a publication
                {"identifier": "10.6084/m9.figshare.123", "scheme": "doi",
                 "relation_type": {"id": "iscitedby"},
                 "resource_type": {"id": "dataset"}},
            ],
        },
    }


@pytest.fixture
def dryad_mirror_record():
    """Record from the Zenodo 'dryad' community with an external Dryad DOI,
    no description, and an affiliation with a non-US 'National Cancer Institute'."""
    return {
        "id": "8044529",
        "parent": {"id": "8044528",
                   "communities": {"entries": [{"slug": "dryad"}]}},
        "pids": {"doi": {"identifier": "10.5061/dryad.abc123",
                         "provider": "external"}},
        "links": {"self_html": "https://zenodo.org/records/8044529"},
        "access": {"status": "open", "files": "public"},
        "metadata": {
            "title": "Mouse survival data",
            "description": "<p><br></p>",
            "publication_date": "2023-06-16",
            "creators": [
                {"person_or_org": {"type": "personal", "name": "Rossi, Anna",
                                   "given_name": "Anna", "family_name": "Rossi"},
                 "affiliations": [{"name": "National Cancer Institute IRCCS "
                                           "Fondazione G. Pascale"}]},
            ],
            "related_identifiers": [
                {"identifier": "10.1038/s41586-023-00001-1", "scheme": "doi",
                 "relation_type": {"id": "iscitedby"}},
            ],
        },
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
        funding = [{"funder": {"name": "National Institutes of Health"},
                    "award": {"number": award}}]
        assert get_nci_core_projects(funding) == expected

    def test_intramural_award_requires_nci_funder(self):
        award = {"number": "1ZIABC011798-07"}
        by_ror = [{"funder": {"id": "040gcmg81"}, "award": award}]
        by_name = [{"funder": {"name": "National Cancer Institute"}, "award": award}]
        other = [{"funder": {"name": "National Institutes of Health"}, "award": award}]
        assert get_nci_core_projects(by_ror) == ["ZIABC011798"]
        assert get_nci_core_projects(by_name) == ["ZIABC011798"]
        assert get_nci_core_projects(other) == []

    def test_duplicates_removed_and_missing_values_handled(self):
        funding = [{"award": {"number": "R01CA111111-01"}},
                   {"award": {"number": "R01CA111111-02"}},
                   {"funder": {"name": "National Cancer Institute"}}]
        assert get_nci_core_projects(funding) == ["R01CA111111"]
        assert get_nci_core_projects(None) == []


class TestNciAffiliation:
    """Tests for telling the US National Cancer Institute from namesakes."""

    @pytest.mark.parametrize("name, expected", [
        ("National Cancer Institute", True),
        ("National Cancer Institute, NIH, Bethesda, MD", True),
        ("Regina Elena National Cancer Institute", False),
        ("National Cancer Institute, Cairo University", False),
        ("National Cancer Institute, Bangkok, Thailand", False),
        # Affiliations listing several institutions are checked per part
        ("Fondazione Pascale; National Cancer Institute", True),
        ("Frederick National Laboratory for Cancer Research", False),
        (None, False),
    ])
    def test_is_nci_name(self, name, expected):
        assert is_nci_name(name) is expected

    def test_affiliation_by_ror_or_name(self, zenodo_record, dryad_mirror_record):
        assert is_nci_affiliated(zenodo_record["metadata"]["creators"])
        assert not is_nci_affiliated(dryad_mirror_record["metadata"]["creators"])
        assert is_nci_affiliated([{"affiliations": [{"id": "040gcmg81"}]}])
        assert not is_nci_affiliated(None)


class TestFormatters:
    """Tests for name, description, license, keyword and link formatting."""

    def test_creator_names(self, zenodo_record):
        creators = zenodo_record["metadata"]["creators"] + [
            {"person_or_org": {"type": "personal", "name": "Iannacone M5,",
                               "family_name": "Iannacone M5"}},
            {"person_or_org": {"type": "personal", "name": "Hunt, Brian",
                               "given_name": "Brian", "family_name": "Hunt"}},
        ]
        assert format_creator_names(creators) == (
            "Brian Hunt;Eric Fagerberg;Imaging Data Commons, NCI;Iannacone M5")
        assert format_creator_names(None) == ""

    def test_description_sanitized_and_ascii_safe(self, zenodo_record):
        result = format_description(zenodo_record["metadata"]["description"],
                                    "https://zenodo.org/records/17000001")
        assert result == (
            "<p>Imaging data from the Caf&#233; study.</p> "
            "<p>Don&#39;t miss <a href=\"https://zenodo.org/records/1\" "
            "rel=\"noopener noreferrer\">this</a>.</p>")

    @pytest.mark.parametrize("description", [
        None, "", "<p> </p>", "<p><br></p>", "<p>&nbsp;</p>"])
    def test_missing_description_gets_placeholder(self, description):
        assert format_description(description, "https://zenodo.org") == NO_DESCRIPTION

    def test_limitations_access_then_licenses(self, zenodo_record):
        assert format_limitations(zenodo_record) == (
            "Restricted file access;"
            "Creative Commons Attribution 4.0 International")

        embargoed = {"access": {"status": "embargoed",
                                "embargo": {"until": "2027-01-01"}},
                     "metadata": {"rights": [{"id": "other-at"},
                                             {"title": {"en": "Terms; see paper"}}]}}
        assert format_limitations(embargoed) == (
            "Embargoed file access until 2027-01-01;other-at;Terms, see paper")
        assert format_limitations({"access": {"status": "open"}}) == ""

    def test_related_terms_split_on_semicolons_and_deduplicated(self, zenodo_record):
        assert format_related_terms(zenodo_record["metadata"]["subjects"]) == (
            "T cells;Sarcoma;Mouse")

    @pytest.mark.parametrize("identifier, scheme, expected", [
        ("https://github.com/example/repo", "url", "https://github.com/example/repo"),
        ("10.1016/j.ccell.2025.09.005", "doi",
         "https://doi.org/10.1016/j.ccell.2025.09.005"),
        # Whitespace and trailing punctuation entered by depositors
        ("https://doi.org/10.1371/ journal.ppat.1012934.", "doi",
         "https://doi.org/10.1371/journal.ppat.1012934"),
        ("doi:10.1234/abc.", "doi", "https://doi.org/10.1234/abc"),
        ("41043437", "pmid", "https://pubmed.ncbi.nlm.nih.gov/41043437/"),
        ("arXiv:2101.00001", "arxiv", "https://arxiv.org/abs/2101.00001"),
        ("GSE275329", "other", None),
    ])
    def test_normalize_related_link(self, identifier, scheme, expected):
        assert normalize_related_link(identifier, scheme) == expected

    def test_study_links_publications_first_versions_skipped(self, zenodo_record):
        assert get_study_links(zenodo_record) == (
            "https://doi.org/10.1016/j.ccell.2025.09.005;"
            "https://pubmed.ncbi.nlm.nih.gov/41043437/;"
            "https://doi.org/10.6084/m9.figshare.123;"
            "https://github.com/example/repo")

    def test_study_links_dryad_landing_page_first(self, dryad_mirror_record):
        assert get_study_links(dryad_mirror_record) == (
            "https://datadryad.org/dataset/doi:10.5061/dryad.abc123;"
            "https://doi.org/10.1038/s41586-023-00001-1")

    def test_no_dryad_link_for_zenodo_doi_in_dryad_community(self, dryad_mirror_record):
        dryad_mirror_record["pids"]["doi"]["identifier"] = "10.5281/zenodo.8044529"
        assert "datadryad.org" not in get_study_links(dryad_mirror_record)

    def test_publication_ids(self, zenodo_record):
        # Version links and non-publication resource types are excluded
        assert get_publication_ids(zenodo_record) == (
            ["10.1016/j.ccell.2025.09.005"], ["41043437"])

    def test_publication_ids_from_external_record_doi(self, zenodo_record,
                                                      dryad_mirror_record):
        zenodo_record["metadata"]["related_identifiers"] = [
            {"identifier": "https://pubmed.ncbi.nlm.nih.gov/12345/",
             "scheme": "url", "relation_type": {"id": "ispublishedin"}}]
        zenodo_record["pids"]["doi"]["identifier"] = "10.2147/CLEP.S464104"
        assert get_publication_ids(zenodo_record) == (
            ["10.2147/CLEP.S464104"], ["12345"])
        # Dryad DOIs of mirrored records are not publications
        assert get_publication_ids(dryad_mirror_record) == (
            ["10.1038/s41586-023-00001-1"], [])


# ============================================================
# Zenodo API calls
# ============================================================

def _response(status=200, payload=None, headers=None):
    response = MagicMock()
    response.status_code = status
    response.headers = headers or {}
    response.json.return_value = payload
    response.text = json.dumps(payload)
    return response


class TestZenodoSession:
    """Tests for request headers."""

    def test_token_sent_only_when_present(self):
        with build_zenodo_session("secret") as session:
            assert session.headers["Authorization"] == "Bearer secret"
            assert session.headers["Accept"] == "application/vnd.inveniordm.v1+json"
        with build_zenodo_session() as session:
            assert "Authorization" not in session.headers
            assert session.headers["User-Agent"] == config.ZENODO_USER_AGENT


class TestGetZenodoPage:
    """Tests for requests with retries and rate limiting."""

    def test_retries_rate_limit_then_succeeds(self):
        session = MagicMock()
        session.get.side_effect = [_response(429, headers={"Retry-After": "7"}),
                                   _response(200, {"hits": {}})]
        with patch("modules.gather_zenodo_data.time.sleep") as mock_sleep:
            result = get_zenodo_page(session, "https://example.org/api", {"q": "x"})

        assert result == {"hits": {}}
        assert session.get.call_count == 2
        assert session.get.call_args.kwargs["params"] == {"q": "x"}
        mock_sleep.assert_called_once_with(7)

    def test_retries_connection_error(self):
        session = MagicMock()
        session.get.side_effect = [requests.exceptions.ConnectionError(),
                                   _response(200, {"hits": {}})]
        with patch("modules.gather_zenodo_data.time.sleep") as mock_sleep:
            assert get_zenodo_page(session, "https://example.org/api") == {"hits": {}}
        mock_sleep.assert_called_once_with(2)

    def test_raises_after_persistent_server_errors(self):
        session = MagicMock()
        session.get.return_value = _response(503)
        with patch("modules.gather_zenodo_data.time.sleep"):
            with pytest.raises(RuntimeError, match="failed after 5 attempts"):
                get_zenodo_page(session, "https://example.org/api")

    def test_client_error_raises_without_retry(self):
        session = MagicMock()
        session.get.return_value = _response(
            400, {"message": "Page size cannot be greater than 25."})
        with patch("modules.gather_zenodo_data.time.sleep") as mock_sleep:
            with pytest.raises(RuntimeError, match="HTTP 400.*greater than 25"):
                get_zenodo_page(session, "https://example.org/api")
        assert session.get.call_count == 1
        mock_sleep.assert_not_called()

    def test_retry_after_ignored_on_success(self):
        """Zenodo sends Retry-After on every response, not only on errors."""
        session = MagicMock()
        session.get.return_value = _response(200, {"hits": {}}, headers={
            "Retry-After": "60", "X-RateLimit-Remaining": "29"})
        with patch("modules.gather_zenodo_data.time.sleep") as mock_sleep:
            get_zenodo_page(session, "https://example.org/api")
        mock_sleep.assert_not_called()

    def test_waits_for_rate_limit_reset(self):
        headers = {"X-RateLimit-Remaining": "0", "X-RateLimit-Reset": "1010"}
        with patch("modules.gather_zenodo_data.time.time", return_value=1000), \
             patch("modules.gather_zenodo_data.time.sleep") as mock_sleep:
            wait_for_rate_limit(headers)
        mock_sleep.assert_called_once_with(11)


class TestGetZenodoSearchRecords:
    """Tests for paging through search results."""

    def test_follows_next_links_and_deduplicates(self, zenodo_record,
                                                 dryad_mirror_record):
        next_url = "https://zenodo.org/api/records?page=2&q=x&size=1"
        pages = [
            {"hits": {"total": 2, "hits": [zenodo_record]},
             "links": {"next": next_url}},
            # A record repeated across pages after results shifted
            {"hits": {"total": 2, "hits": [zenodo_record, dryad_mirror_record]},
             "links": {}},
        ]
        session = MagicMock()
        with patch("modules.gather_zenodo_data.get_zenodo_page",
                   side_effect=pages) as mock_page, \
             patch("modules.gather_zenodo_data.time.sleep"):
            records = get_zenodo_search_records(session, '"x"', "dataset",
                                                "mostrecent", 1)

        assert [r["id"] for r in records] == ["17000001", "8044529"]
        first, second = mock_page.call_args_list
        assert first.args == (session, config.ZENODO_API_URL, {
            "q": '"x"', "type": "dataset", "sort": "mostrecent",
            "size": 1, "page": 1})
        # The next link already includes all query parameters
        assert second.args == (session, next_url, None)


# ============================================================
# PMID mapping
# ============================================================

class TestGetPmidsForDois:
    """Tests for mapping DOIs to PMIDs."""

    def test_keeps_only_unique_matches_and_reuses_checkpoint(self, tmp_path):
        path = str(tmp_path / "pmids.csv")
        matches = {"10.1/one": ["111"], "10.1/none": [], "10.1/many": ["1", "2"]}

        with patch("modules.gather_zenodo_data.get_pmid_for_doi",
                   side_effect=lambda doi: matches[doi]), \
             patch("modules.gather_zenodo_data.time.sleep"):
            result = get_pmids_for_dois(list(matches), path)
        assert result == {"10.1/one": "111", "10.1/none": "", "10.1/many": ""}

        # Second run searches only the new DOI
        matches["10.1/new"] = ["222"]
        with patch("modules.gather_zenodo_data.get_pmid_for_doi",
                   side_effect=lambda doi: matches[doi]) as mock_search, \
             patch("modules.gather_zenodo_data.time.sleep"):
            result = get_pmids_for_dois(list(matches), path)
        mock_search.assert_called_once_with("10.1/new")
        assert result["10.1/new"] == "222"


# ============================================================
# Mapping to the INS data model
# ============================================================

class TestBuildZenodoDataframe:
    """Tests for mapping Zenodo records to INS dataset columns."""

    def test_maps_fields(self, zenodo_record):
        df = build_zenodo_dataframe(
            [zenodo_record], {"10.1016/j.ccell.2025.09.005": "40000000"},
            program_ids=["omf"], docs=["DCB"])
        row = df.iloc[0]

        assert list(df.columns[:len(DATASET_COLUMNS)]) == DATASET_COLUMNS
        assert row["type"] == "zenodo_dataset"
        assert row["dataset_source_repo"] == "Zenodo"
        assert row["dataset_source_id"] == "17000001"
        assert row["dataset_source_url"] == "https://zenodo.org/records/17000001"
        assert row["dataset_title"] == "Tumor <em>imaging</em> collection"
        assert row["PI_name"] == "Brian Hunt;Eric Fagerberg;Imaging Data Commons, NCI"
        assert row["funding_source"] == "R01CA237037"
        assert row["dataset_pmid"] == "41043437;40000000"
        assert row["dataset_doc"] == "DCB"
        assert row["program_id"] == "omf"
        # Partial dates are kept as published
        assert row["release_date"] == "2025-06"
        assert row["primary_disease"] == "Not Reported"
        assert row["related_terms"] == "T cells;Sarcoma;Mouse"
        assert row["limitations_for_reuse"].startswith("Restricted file access")
        assert row["access_status"] == "restricted"
        assert row["communities"] == "nci-idc"
        assert row["nci_funded"] and row["nci_affiliated"]
        assert row["funders_raw"] == (
            "National Cancer Institute: 5R01CA237037-05 | Mark Foundation: 21-057-ELA")

    def test_uuid_from_concept_record_is_stable_across_versions(self, zenodo_record):
        first = build_zenodo_dataframe([zenodo_record]).iloc[0]["dataset_uuid"]
        zenodo_record["id"] = "17000002"
        second = build_zenodo_dataframe([zenodo_record]).iloc[0]["dataset_uuid"]
        expected = uuid.uuid5(
            uuid.UUID("12345678-1234-5678-1234-567812345678"), "Zenodo||17000000")
        assert first == second == str(expected)

    def test_sparse_record_gets_blank_values(self, dryad_mirror_record):
        row = build_zenodo_dataframe([dryad_mirror_record]).iloc[0]
        assert row["description"] == NO_DESCRIPTION
        assert row["funding_source"] == ""
        assert row["dataset_pmid"] == ""
        assert row["limitations_for_reuse"] == ""
        assert row["related_terms"] == ""
        assert row["dataset_doc"] == ""
        assert not row["nci_funded"] and not row["nci_affiliated"]


# ============================================================
# gather_zenodo_data (integration)
# ============================================================

class TestGatherZenodoData:
    """Integration tests for the main gather_zenodo_data function."""

    @pytest.fixture
    def zenodo_config(self, tmp_path):
        paths = {
            "ZENODO_INTERMED_DIR": str(tmp_path) + "/",
            "ZENODO_RAW_JSON_PATH": str(tmp_path / "raw.json"),
            "ZENODO_PMID_MAPPING_PATH": str(tmp_path / "pmids.csv"),
            "ZENODO_INTERMED_CSV": str(tmp_path / "zenodo_datasets.csv"),
            "PROJECTS_INTERMED_PATH": str(tmp_path / "missing_project.csv"),
            "PROGRAMS_INTERMED_PATH": str(tmp_path / "missing_program.csv"),
        }
        with patch.multiple(config, **paths):
            yield paths

    @pytest.mark.parametrize("token, per_page", [
        ("", config.ZENODO_PER_PAGE),
        ("secret", config.ZENODO_PER_PAGE_WITH_TOKEN),
    ])
    def test_fetches_and_saves_raw_json(self, zenodo_config, zenodo_record,
                                        token, per_page):
        with patch("modules.gather_zenodo_data.get_api_token", return_value=token), \
             patch("modules.gather_zenodo_data.get_zenodo_search_records",
                   return_value=[zenodo_record]) as mock_api, \
             patch("modules.gather_zenodo_data.get_pmids_for_dois", return_value={}):
            gather_zenodo_data()

        assert mock_api.call_args.args[1:] == (
            config.ZENODO_SEARCH_QUERY, config.ZENODO_RESOURCE_TYPE,
            config.ZENODO_SORT, per_page)
        with open(zenodo_config["ZENODO_RAW_JSON_PATH"], encoding="utf-8") as f:
            assert json.load(f) == [zenodo_record]

    def test_reuses_raw_json_without_api_call(self, zenodo_config, zenodo_record,
                                              dryad_mirror_record):
        with open(zenodo_config["ZENODO_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump([zenodo_record, dryad_mirror_record], f)

        with patch("modules.gather_zenodo_data.get_zenodo_search_records") as mock_api, \
             patch("modules.gather_zenodo_data.get_pmid_for_doi",
                   return_value=["40000000"]), \
             patch("modules.gather_zenodo_data.time.sleep"):
            df = gather_zenodo_data()

        mock_api.assert_not_called()
        saved = pd.read_csv(zenodo_config["ZENODO_INTERMED_CSV"], dtype=str,
                            keep_default_na=False)
        assert len(df) == len(saved) == 2
        assert saved.loc[0, "dataset_pmid"] == "41043437;40000000"
        # DOC mapping skipped gracefully when project/program files are missing
        assert (saved["dataset_doc"] == "").all()

    def test_maps_docs_from_csvs(self, zenodo_config, zenodo_record,
                                 dryad_mirror_record):
        pd.DataFrame({
            "project_id": ["R01CA237037", "R01CA237037"],
            "program.program_id": ["beta", "alpha"],
        }).to_csv(zenodo_config["PROJECTS_INTERMED_PATH"], index=False)
        pd.DataFrame({
            "program_id": ["beta", "alpha"],
            "doc": ["DCTD;DCP", "DCB;DCTD"],
        }).to_csv(zenodo_config["PROGRAMS_INTERMED_PATH"], index=False)
        with open(zenodo_config["ZENODO_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump([dryad_mirror_record, zenodo_record], f)

        with patch("modules.gather_zenodo_data.get_pmids_for_dois", return_value={}):
            df = gather_zenodo_data()

        assert df[["program_id", "dataset_doc"]].values.tolist() == [
            ["", ""], ["alpha;beta", "DCB;DCP;DCTD"]]

    def test_nci_related_only_filter(self, zenodo_config, zenodo_record,
                                     dryad_mirror_record):
        with open(zenodo_config["ZENODO_RAW_JSON_PATH"], "w", encoding="utf-8") as f:
            json.dump([zenodo_record, dryad_mirror_record], f)

        with patch.object(config, "ZENODO_NCI_RELATED_ONLY", True), \
             patch("modules.gather_zenodo_data.get_pmids_for_dois", return_value={}):
            df = gather_zenodo_data()

        assert df["dataset_source_id"].tolist() == ["17000001"]

    def test_packaged_output(self, zenodo_record, dryad_mirror_record, tmp_path):
        """Zenodo records pass through packaging as INS dataset nodes."""
        intermed_csv = str(tmp_path / "zenodo_datasets.csv")
        build_zenodo_dataframe([zenodo_record, dryad_mirror_record]).to_csv(
            intermed_csv, index=False)
        output_path = str(tmp_path / "zenodo_datasets.tsv")

        # Packaging reads the intermediate as text, as in package_output_data
        with patch.object(config, "ZENODO_OUTPUT_PATH", output_path):
            package_zenodo_datasets(pd.read_csv(intermed_csv, dtype=str),
                                    config.COLUMN_CONFIGS)

        packaged = pd.read_csv(output_path, sep="\t", dtype=str,
                               keep_default_na=False)
        assert packaged["type"].tolist() == ["dataset", "dataset"]
        # HTML is removed from titles but kept in descriptions
        assert packaged.loc[0, "dataset_title"] == "Tumor imaging collection"
        assert packaged.loc[0, "description"].startswith(
            "<p>Imaging data from the Caf&#233; study.</p>")
        assert packaged.loc[0, "release_date"] == "2025-06"
        assert packaged.loc[1, "description"] == NO_DESCRIPTION
        assert "nci_funded" not in packaged.columns
        assert "record_doi" not in packaged.columns


# ============================================================
# Live API smoke tests — run by default, excluded in CI with -m "not live_api"
# ============================================================

@pytest.mark.live_api
@pytest.mark.xfail(reason="Live Zenodo API — may be slow or unavailable",
                   raises=AssertionError)
class TestZenodoApiLive:
    """Live smoke tests for the Zenodo Records API.
    Excluded in CI with -m "not live_api". To skip locally, use the same flag.
    """

    def test_search_returns_expected_structure(self):
        """Verify the search endpoint returns datasets in InvenioRDM format
        with the fields used for mapping."""
        with build_zenodo_session() as session:
            page = get_zenodo_page(session, config.ZENODO_API_URL, {
                "q": config.ZENODO_SEARCH_QUERY,
                "type": config.ZENODO_RESOURCE_TYPE,
                "sort": config.ZENODO_SORT, "size": 2})

        assert page["hits"]["total"] > 0
        records = page["hits"]["hits"]
        assert len(records) == 2
        for field in ("id", "parent", "pids", "links", "access", "metadata"):
            assert field in records[0]
        for field in ("title", "creators", "publication_date", "resource_type"):
            assert field in records[0]["metadata"]
        assert records[0]["metadata"]["resource_type"]["id"] == "dataset"
        assert "person_or_org" in records[0]["metadata"]["creators"][0]
