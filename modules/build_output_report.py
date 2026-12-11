"""
build_output_report.py
2026-12-10 ZD

Lightweight, manually-triggered QA step that summarizes the final TSVs
expected to be loaded into INS. Use the report to compare expected counts
against actual counts after data loading.

Output TSVs are only read, never changed. For each configured file, this script:
    1. Counts data rows (excluding the header; quoted multiline fields
       count as a single row) and distinct nonblank load identifiers
    2. For dataset files, counts rows and IDs per dataset_source_repo value
    3. Flags missing or malformed files and marks affected totals incomplete

Row counts include duplicates. Top-level unique_ids counts sum each file's
distinct-ID count, retaining duplicates across files (including subset clones).
Breakdown unique_ids counts are distinct within each file/repository group.
Blank IDs are excluded from unique_ids but their rows are still counted.

Run from the repository root:
    python -m modules.build_output_report

Input:
    - config.OUTPUT_REPORT_FILES (dict of type label: list of TSV paths)
    - config.OUTPUT_REPORT_ID_COLUMNS (load identifier column for each type)
    - config.OUTPUT_REPORT_VERSION_KEYS (version settings grouped by category)

Output:
    - Console printout of the Expected Load Counts section and any issues
    - config.OUTPUT_REPORT_PATH (dated TXT report with a load overview,
      per-type totals, per-file counts, and the settings used)

Exit codes:
    0 - All configured files counted
    1 - Report written, but one or more files were missing or unreadable
"""

import csv
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

import config


LOAD_TYPES = {
    "Programs": "program",
    "Resources": "resource",
    "Datasets": "dataset",
    "Projects": "project",
    "Grants": "grant",
    "Publications": "publication",
    "Filedata": "file",
}


def count_rows(
    path: Path, id_column: str, dataset: bool = False,
) -> tuple[int, set[str], Counter[str], dict[str, set[str]]]:
    """Count TSV records and distinct nonblank IDs, optionally grouped by repo."""
    ids: set[str] = set()
    counts: Counter[str] = Counter()
    repo_ids: dict[str, set[str]] = {}
    total = 0
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        header = next(reader, [])
        if not header:
            raise ValueError("Missing TSV header")
        id_index = header.index(id_column)
        repo_index = header.index("dataset_source_repo") if dataset else None
        for row in reader:
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError(
                    f"Line {reader.line_num}: expected {len(header)} columns, "
                    f"found {len(row)}"
                )
            total += 1
            identifier = row[id_index].strip()
            if identifier:
                ids.add(identifier)
            if repo_index is not None:
                repo = row[repo_index].strip() or "(blank)"
                counts[repo] += 1
                group_ids = repo_ids.setdefault(repo, set())
                if identifier:
                    group_ids.add(identifier)
    return total, ids, counts, repo_ids


def format_file_breakdown(rows: list[tuple[str, str, str, str, str]]) -> list[str]:
    """Align the file and repository labels and right-align both counts."""
    header = ("type", "filename", "dataset_source_repo", "row_count", "unique_ids")
    table = [header, *rows]
    widths = [max(map(len, column)) for column in zip(*table)]
    return [
        "  " + "  ".join(
            f"{value:{align}{width}}"
            for value, align, width in zip(row, ("<", "<", "<", ">", ">"), widths)
        )
        for row in table
    ]


def build_output_report() -> bool:
    """Write all configured counts and issues; return whether counts are complete."""
    summary: list[str] = []
    file_rows: list[tuple[str, str, str, str, str]] = []
    inputs: list[tuple[str, str]] = []
    issues: list[str] = []
    grand_rows = grand_unique = 0
    incomplete = " (INCOMPLETE; available files only)"
    # Dataset descriptions can exceed csv's default field-size limit.
    previous_limit = csv.field_size_limit(2**31 - 1)
    try:
        for category, paths in config.OUTPUT_REPORT_FILES.items():
            is_dataset = category == "Datasets"
            total = 0
            unique_total = 0
            complete = True
            for filename in paths:
                path = Path(filename)
                prefix = (category, path.name)
                input_label = category
                try:
                    row_count, ids, repo_counts, repo_ids = count_rows(
                        path, config.OUTPUT_REPORT_ID_COLUMNS[category], is_dataset,
                    )
                except (OSError, UnicodeError, csv.Error, ValueError) as exc:
                    complete = False
                    status = "MISSING" if isinstance(exc, FileNotFoundError) else "ERROR"
                    issues.append(f"  [{status}] {path}: {exc}")
                    file_rows.append((*prefix, f"[{status}]", "UNKNOWN", "UNKNOWN"))
                    if is_dataset:
                        input_label += f"/[{status}]"
                else:
                    total += row_count
                    unique_total += len(ids)
                    if is_dataset:
                        repos = sorted(repo_counts)
                        input_label += f"/{', '.join(repos) or '(no rows)'}"
                        if not repos:
                            file_rows.append((*prefix, "(no rows)", "0", "0"))
                        for repo in repos:
                            file_rows.append((
                                *prefix, repo, f"{repo_counts[repo]:,}", f"{len(repo_ids[repo]):,}",
                            ))
                    else:
                        file_rows.append((*prefix, "NA", f"{row_count:,}", f"{len(ids):,}"))
                inputs.append((input_label, str(path)))
            suffix = "" if complete else incomplete
            summary.append(f"  {LOAD_TYPES[category]:<15} {total:>12,} {unique_total:>12,}{suffix}")
            grand_rows += total
            grand_unique += unique_total
    finally:
        csv.field_size_limit(previous_limit)

    total_suffix = incomplete if issues else ""
    summary_header = f"{'type':<15} {'row_count':>12} {'unique_ids':>12}"
    summary_section = [
        "EXPECTED LOAD COUNTS",
        "-" * 70,
        f"  {summary_header}",
        *summary,
        "  " + "-" * len(summary_header),
        f"  {'Total Records':<15} {grand_rows:>12,} {grand_unique:>12,}{total_suffix}",
    ]
    versions: list[str] = []
    for category, names in config.OUTPUT_REPORT_VERSION_KEYS.items():
        versions.append(f"  {category}")
        versions.extend(f"    {name}: {getattr(config, name)}" for name in sorted(names))

    expected_files = sum(len(paths) for paths in config.OUTPUT_REPORT_FILES.values())
    node_types = {LOAD_TYPES[category] for category in config.OUTPUT_REPORT_FILES}
    file_order = ("Programs", "Projects", "Grants", "Publications", "Filedata", "Resources", "Datasets")
    inputs.sort(key=lambda item: (
        file_order.index(item[0].split("/", 1)[0]),
        item[0].casefold(),
        item[1].casefold(),
    ))
    file_rows.sort(key=lambda row: (
        file_order.index(row[0]),
        row[2].casefold(),
        row[1].casefold(),
    ))
    label_width = max((len(label) + 1 for label, _ in inputs), default=0)
    lines = [
        "=" * 70,
        "  INS Data Loading Validation Report",
        f"  Generated: {datetime.now():%Y-%m-%d %H:%M:%S}",
        "=" * 70,
        "",
        "AT-A-GLANCE",
        "-" * 70,
        f"  Total TSV files expected: {expected_files:,}",
        f"  Total node types: {len(node_types):,}",
        "",
        *summary_section,
        "",
        "COUNT BY FILE AND DATASET REPOSITORY",
        "-" * 70,
        *format_file_breakdown(file_rows),
        "",
        "CONFIGURED VERSIONS",
        "-" * 70,
        *versions,
        "",
        "CONFIGURED INPUT FILES",
        "-" * 70,
        *(f"  {label + ':':<{label_width}}  {path}" for label, path in inputs),
        "",
        "LOAD IDENTIFIER COLUMNS",
        "-" * 70,
        *(f"  {category}: {config.OUTPUT_REPORT_ID_COLUMNS[category]}"
          for category in config.OUTPUT_REPORT_FILES),
        "",
        "ISSUES",
        "-" * 70,
        *(issues or ["  None. All configured files counted."]),
        "",
        "NOTES",
        "-" * 70,
        "row_count: TSV data rows, including duplicate IDs; excludes headers.",
        "unique_ids: distinct nonblank load IDs within each file/repository group.",
        "Top-level unique_ids sums file-level distinct counts, not group counts.",
        "Duplicates across files (including subset clones) remain in totals.",
        "Total node types counts the distinct configured load types.",
        "Blank IDs are excluded from unique_ids, not row_count.",
        "Compare these counts manually with actual counts after loading.",
        "",
        "Status: INCOMPLETE - resolve issues before comparing load counts."
        if issues else "Status: COMPLETE - expected counts ready for manual comparison.",
    ]
    report_path = Path(config.OUTPUT_REPORT_PATH)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n" + "\n".join(summary_section) + "\n")
    print(f"[{'WARN' if issues else 'OK'}] Output report -> {report_path}")
    if issues:
        print("\n".join(issues))
    return not issues


if __name__ == "__main__":
    sys.exit(0 if build_output_report() else 1)
