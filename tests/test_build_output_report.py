"""Focused tests for the standalone expected-load count report."""

import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

from modules import build_output_report as report


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerows(rows)
    return str(path)


@pytest.fixture
def report_path(tmp_path, monkeypatch):
    path = tmp_path / "reports" / "report.txt"
    monkeypatch.setattr(report.config, "OUTPUT_REPORT_PATH", str(path))
    return path


def test_counts_all_configured_types_and_repositories(
    tmp_path, monkeypatch, report_path, capsys,
):
    files = {}
    for category in ("Programs", "Projects", "Grants", "Publications", "Resources", "Filedata"):
        files[category] = [write_tsv(
            tmp_path / f"{category}.tsv",
            [[report.config.OUTPUT_REPORT_ID_COLUMNS[category], "description"],
             ["same", "quoted\tvalue\nsecond line"], ["same", ""]],
        )]
    files["Datasets"] = [
        write_tsv(tmp_path / "mixed.tsv", [
            ["dataset_uuid", "dataset_source_repo", "description"],
            ["shared", "GEO", "x" * 150_000],
            ["shared", "GDC", "one\ntwo"],
            ["shared", "GEO", ""],
            ["blank-repo", "", ""],
            ["compound", "GEO;GDC", ""],
            ["", "GDC", ""],
        ]),
        write_tsv(tmp_path / "clones.tsv", [
            ["dataset_uuid", "dataset_source_repo"],
            ["shared", "GDC"], ["shared", "GDC"],
        ]),
        write_tsv(tmp_path / "empty.tsv", [["dataset_uuid", "dataset_source_repo"]]),
    ]
    monkeypatch.setattr(report.config, "OUTPUT_REPORT_FILES", {
        category: files[category] for category in report.config.OUTPUT_REPORT_FILES
    })
    monkeypatch.setattr(report.config, "RESOURCES_VERSION", None)
    monkeypatch.setattr(report.config, "VIVLI_VERSION", "2026-12-10")
    previous_limit = csv.field_size_limit()

    assert report.build_output_report() is True

    text = report_path.read_text(encoding="utf-8")
    title, glance, summary, breakdown, versions, inputs, identifiers, issues, notes, status = (
        text.strip().split("\n\n")
    )
    assert "INS Data Loading Validation Report" in title
    assert glance.splitlines()[0] == "AT-A-GLANCE"
    assert "Total TSV files expected: 9" in glance
    assert "Total node types: 7" in glance
    assert "Unique nodes" not in text
    assert summary.startswith("EXPECTED LOAD COUNTS\n")
    load_types = ["program", "resource", "dataset", "project", "grant", "publication", "file"]
    assert [line.split()[0] for line in summary.splitlines()[3:-2]] == load_types
    for load_type in load_types:
        rows, unique = (8, 4) if load_type == "dataset" else (2, 1)
        assert f"  {load_type:<15} {rows:>12,} {unique:>12,}\n" in summary
    assert summary.splitlines()[-1].split() == ["Total", "Records", "20", "10"]
    assert summary in capsys.readouterr().out

    heading, _, header, *table = breakdown.splitlines()
    assert heading == "COUNT BY FILE AND DATASET REPOSITORY"
    assert header.split() == ["type", "filename", "dataset_source_repo", "row_count", "unique_ids"]
    bounds = [header.index(column) for column in header.split()] + [len(header)]
    assert all(len(row) == len(header) for row in table)
    assert [
        tuple(row[start:end].strip() for start, end in zip(bounds, bounds[1:]))
        for row in table
    ] == [
        ("Programs", "Programs.tsv", "NA", "2", "1"),
        ("Projects", "Projects.tsv", "NA", "2", "1"),
        ("Grants", "Grants.tsv", "NA", "2", "1"),
        ("Publications", "Publications.tsv", "NA", "2", "1"),
        ("Filedata", "Filedata.tsv", "NA", "2", "1"),
        ("Resources", "Resources.tsv", "NA", "2", "1"),
        ("Datasets", "mixed.tsv", "(blank)", "1", "1"),
        ("Datasets", "empty.tsv", "(no rows)", "0", "0"),
        ("Datasets", "clones.tsv", "GDC", "2", "1"),
        ("Datasets", "mixed.tsv", "GDC", "2", "1"),
        ("Datasets", "mixed.tsv", "GEO", "2", "1"),
        ("Datasets", "mixed.tsv", "GEO;GDC", "1", "1"),
    ]
    assert versions.startswith("CONFIGURED VERSIONS\n")
    assert [line.strip() for line in versions.splitlines() if line.startswith("  ")
            and not line.startswith("    ")] == ["Programs", "Datasets", "Resources", "Filedata"]
    programs = versions.split("\n  Programs\n", 1)[1].split("\n  Datasets\n", 1)[0]
    assert [line.strip().split(":")[0] for line in programs.splitlines()] == [
        "ICITE_VERSION", "OVERRIDE_DATE", "QUALTRICS_TYPE", "QUALTRICS_VERSION", "TIMESTAMP",
    ]
    assert "VIVLI_VERSION: 2026-12-10" in versions
    assert "  Resources\n    RESOURCES_VERSION: None" in versions
    assert "  Filedata\n    CTD2_VERSION:" in versions
    assert inputs.startswith("CONFIGURED INPUT FILES\n")
    input_rows = inputs.splitlines()[2:]
    expected_inputs = [
        (category, files[category][0])
        for category in ("Programs", "Projects", "Grants", "Publications", "Filedata", "Resources")
    ] + [
        ("Datasets/(blank), GDC, GEO, GEO;GDC", files["Datasets"][0]),
        ("Datasets/(no rows)", files["Datasets"][2]),
        ("Datasets/GDC", files["Datasets"][1]),
    ]
    path_starts = []
    for line, (label, path) in zip(input_rows, expected_inputs, strict=True):
        assert line.strip().startswith(label + ":")
        assert line.endswith(str(Path(path)))
        path_starts.append(line.index(str(Path(path))))
    assert len(set(path_starts)) == 1
    assert all(inputs.count(str(Path(path))) == 1 for paths in files.values() for path in paths)
    assert identifiers.startswith("LOAD IDENTIFIER COLUMNS\n")
    assert issues.startswith("ISSUES\n")
    assert notes.startswith("NOTES\n")
    assert "row_count: TSV data rows" in notes
    assert status.startswith("Status: COMPLETE")
    assert csv.field_size_limit() == previous_limit


@pytest.mark.parametrize("bad_rows", [
    [],
    [["wrong_header"], ["GEO"]],
    [["dataset_uuid", "dataset_source_repo"], ["id"]],
    [["dataset_source_repo"], ["GEO"]],
    [["dataset_uuid"], ["id"]],
])
def test_missing_and_invalid_files_still_write_report(
    tmp_path, monkeypatch, report_path, bad_rows,
):
    good = write_tsv(tmp_path / "good.tsv", [
        ["dataset_uuid", "dataset_source_repo"], ["id", "GEO"],
    ])
    bad = write_tsv(tmp_path / "invalid.tsv", bad_rows)
    missing = str(tmp_path / "missing.tsv")
    monkeypatch.setattr(report.config, "OUTPUT_REPORT_FILES", {
        "Programs": [missing],
        "Datasets": [good, missing, bad],
    })

    assert report.build_output_report() is False

    text = report_path.read_text(encoding="utf-8")
    assert "Total TSV files expected: 4" in text
    assert "Total node types: 2\n" in text
    assert re.search(r"^  dataset +1 +1 \(INCOMPLETE;", text, re.MULTILINE)
    assert re.search(r"^  program +0 +0 \(INCOMPLETE;", text, re.MULTILINE)
    assert re.search(r"^  Total Records +1 +1 \(INCOMPLETE;", text, re.MULTILINE)
    assert re.search(r"^  Datasets +good\.tsv +GEO +1 +1$", text, re.MULTILINE)
    assert re.search(r"^  Programs +missing\.tsv +\[MISSING\] +UNKNOWN +UNKNOWN$", text, re.MULTILINE)
    assert re.search(r"^  Datasets +invalid\.tsv +\[ERROR\] +UNKNOWN +UNKNOWN$", text, re.MULTILINE)
    assert re.search(r"Datasets/\[MISSING\]: +" + re.escape(str(Path(missing))), text)
    assert re.search(r"Datasets/\[ERROR\]: +" + re.escape(str(Path(bad))), text)
    assert "Status: INCOMPLETE" in text


def test_cli_exits_nonzero_after_saving_incomplete_report(tmp_path, report_path):
    files = {"Datasets": [str(tmp_path / "missing.tsv")]}
    result = subprocess.run(
        [
            sys.executable, "-c",
            "import config, runpy; "
            f"config.OUTPUT_REPORT_FILES = {files!r}; "
            f"config.OUTPUT_REPORT_PATH = {str(report_path)!r}; "
            "runpy.run_module('modules.build_output_report', run_name='__main__')",
        ],
        cwd=Path(report.__file__).resolve().parents[1],
        capture_output=True,
        text=True,
    )

    assert result.returncode == 1, result.stderr
    assert "[MISSING]" in result.stdout
    assert "Status: INCOMPLETE" in report_path.read_text(encoding="utf-8")
