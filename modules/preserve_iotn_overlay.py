"""
preserve_iotn_overlay.py
2026-11-30

This module preserves IOTN catalog enrichment when the dbGaP, GEO, and SRA
dataset writers rebuild their packaged TSVs. It also provides shared
validation and tagging helpers for apply_iotn_catalog_tags.py.

For each source, the packaging hook:
    1. Checks for a saved IOTN-only overlay and reads the current curated tags
    2. Appends listed additional studies absent from the fresh source data
    3. Preserves supplemental UUIDs while keeping fresh source metadata
    4. Applies program terms, curated assay methods, and missing GEO/SRA diseases
    5. Prints coverage and update counts, then returns the dataframe to save

This is a packaging helper, not an independent gathering step. It makes no
network calls and does not inspect normal intermediates or previous TSVs.
Source loading, output writing, and other packaging steps remain with the
caller. Without a saved overlay, the packaging hook leaves the data unchanged
and prints instructions for initializing IOTN.

Input:
    - Fresh source dataframes in packaged schema
    - config.IOTN_TAGS_CSV  (active studies and curated enrichment)
    - config.IOTN_OVERLAY_PATH  (untagged additional metadata and stable UUIDs)

Output:
    - Enriched source dataframes and terminal progress summaries
    - Coverage and field-change dataframes for the standalone application
"""

import os
import re
import uuid

import pandas as pd

import config


DBGAP_ID_PATTERN = re.compile(r'phs\d{6}', re.IGNORECASE)
GEO_LINK_PATTERN = re.compile(r'acc=(G(?:SE|DS)\d+)', re.IGNORECASE)
SOURCES = {
    'dbGaP': {'pattern': DBGAP_ID_PATTERN, 'example': 'phs001657',
             'datatype': 'dbgap_dataset'},
    'GEO': {'pattern': re.compile(r'G(?:SE|DS)\d+', re.IGNORECASE),
           'example': 'GSE262030', 'datatype': 'geo_dataset'},
    'SRA': {'pattern': re.compile(r'[SED]RP\d+', re.IGNORECASE),
           'example': 'SRP496707', 'datatype': 'sra_dataset'},
}
TAGS_REQUIRED_COLS = ['dataset_source_repo', 'dataset_source_id',
                     'related_terms', 'primary_disease', 'related_diseases',
                     'assay_method']
PROGRAM_TERM_PREFIX = 'NCI Program Name: '
DISEASE_FALLBACK_SOURCES = {'GEO', 'SRA'}
MISSING_DISEASE_VALUES = {'', 'not reported'}
OVERLAY_COLUMNS = [
    'dataset_source_repo', 'dataset_source_id', 'dataset_uuid', 'dataset_title',
    'description', 'primary_disease', 'related_diseases', 'related_terms', 'study_links',
]


def normalize_id(source, value):
    """Match dbGaP by core accession and GEO/SRA by uppercase accession."""

    value = str(value).strip()
    if source == 'dbGaP':
        match = DBGAP_ID_PATTERN.search(value)
        return (match.group(0) if match else value).lower()
    return value.upper()


def read_iotn_tags():
    """Read and validate the configured UTF-8 tags CSV."""

    df = pd.read_csv(config.IOTN_TAGS_CSV, dtype=str, keep_default_na=False,
                     encoding='utf-8-sig')
    return validate_iotn_tags(df, config.IOTN_TAGS_CSV)


def validate_iotn_tags(df, path):
    """Validate curated rows, reporting all problems with Excel row numbers.

    Args:
        df (pd.DataFrame): Curated tags read as text, with empty cells preserved.
        path (str): Input path to include in validation errors.

    Returns:
        dict: Curated rows keyed by (source repository, normalized accession).

    Raises:
        ValueError: If required columns, source names, or study IDs are invalid.
    """

    missing = [col for col in TAGS_REQUIRED_COLS if col not in df.columns]
    if missing:
        raise ValueError(f"IOTN tags file {path} is missing columns: "
                         f"{', '.join(missing)}")

    repos = {name.lower(): name for name in SOURCES}
    tags = {}
    errors = []
    for index, row in df.iterrows():
        values = {col: str(value).strip() for col, value in row.items()}
        if not any(values.values()):
            continue
        file_row = index + 2
        source = repos.get(values['dataset_source_repo'].lower())
        if source is None:
            errors.append(f"row {file_row}: dataset_source_repo "
                          f"'{values['dataset_source_repo']}' must be "
                          f"{', '.join(SOURCES)}")
            continue
        raw_id = values['dataset_source_id']
        if not SOURCES[source]['pattern'].fullmatch(raw_id):
            errors.append(f"row {file_row}: dataset_source_id '{raw_id}' is not "
                          f"a clean {source} ID (e.g. "
                          f"{SOURCES[source]['example']}, no version or spaces)")
            continue
        key = (source, normalize_id(source, raw_id))
        if key in tags:
            errors.append(f"row {file_row}: {source} {key[1]} is already on "
                          f"row {tags[key]['file_row']}")
            continue
        tags[key] = {**values, 'file_row': file_row}
    if errors:
        raise ValueError(f"IOTN tags file {path} has problems:\n  "
                         + "\n  ".join(errors))
    return tags


def load_overlay():
    """An absent overlay means the standalone IOTN application has not run."""

    path = config.IOTN_OVERLAY_PATH
    if not os.path.exists(path):
        return None
    return validate_overlay(pd.read_csv(
        path, sep='\t', dtype=str, keep_default_na=False, encoding='utf-8'))


def validate_overlay(cached):
    """Validate untagged additional records and normalize their study IDs.

    Args:
        cached (pd.DataFrame): Saved metadata in packaged schema.

    Returns:
        pd.DataFrame: Validated, all-text metadata with normalized study IDs.

    Raises:
        ValueError: If required columns, identities, titles, or descriptions
            are missing or invalid, or study IDs/UUIDs are duplicated.
    """

    path = config.IOTN_OVERLAY_PATH
    missing = set(OVERLAY_COLUMNS) - set(cached.columns)
    if missing:
        raise ValueError(f"IOTN metadata {path} is missing: {', '.join(sorted(missing))}")
    cached = cached.fillna('').astype(str).copy()
    for index, row in cached.iterrows():
        source = row['dataset_source_repo']
        if source not in SOURCES:
            raise ValueError(f"Invalid source repository {source!r} in {path}")
        source_id = normalize_id(source, row['dataset_source_id'])
        cached.at[index, 'dataset_source_id'] = source_id
        if not SOURCES[source]['pattern'].fullmatch(source_id):
            raise ValueError(f"Invalid study ID {source_id!r} in IOTN metadata {path}")
        try:
            uuid.UUID(row['dataset_uuid'])
        except ValueError as error:
            raise ValueError(f"Invalid UUID for {source_id} in {path}") from error
        if not row['dataset_title'].strip() or not row['description'].strip():
            raise ValueError(f"Missing title or description for {source_id} in {path}")
    if cached.duplicated(['dataset_source_repo', 'dataset_source_id']).any():
        raise ValueError(f"Duplicate study IDs in IOTN metadata {path}")
    if cached['dataset_uuid'].duplicated().any():
        raise ValueError(f"Duplicate UUIDs in IOTN metadata {path}")
    return cached


def split_delimited(cell):
    return [part.strip() for part in str(cell).split(';') if part.strip()]


def normalize_url(url):
    return url.strip().rstrip('/').lower()


def append_delimited(cell, new_values, key=str.lower):
    """Append missing values without changing an already-complete cell."""

    existing = split_delimited(cell)
    seen = {key(value) for value in existing}
    additions = []
    for value in new_values:
        if key(value) not in seen:
            additions.append(value)
            seen.add(key(value))
    if not additions:
        return cell
    separator = '; ' if '; ' in str(cell) else ';'
    return separator.join(existing + additions)


def is_missing_disease(value):
    return str(value).strip().lower() in MISSING_DISEASE_VALUES


def program_terms(cell):
    """Label curated program names, e.g. ARTNet -> NCI Program Name: ARTNet."""

    return [term if term.lower().startswith(PROGRAM_TERM_PREFIX.lower())
            else PROGRAM_TERM_PREFIX + term for term in split_delimited(cell)]


def has_program_terms(cell):
    return any(term.lower().startswith(PROGRAM_TERM_PREFIX.lower())
               for term in split_delimited(cell))


def apply_tags(df, source, tags):
    """Apply curated tags in place, preserving existing source diseases.

    Curated program names are labeled before appending to related_terms, and
    a non-blank curated assay_method replaces the source assay_method.

    Args:
        df (pd.DataFrame): Source records in packaged schema.
        source (str): Source repository name: dbGaP, GEO, or SRA.
        tags (dict): Curated rows keyed by (source, normalized accession).

    Returns:
        list: Field-change records with old/new values and tags-file row numbers.
    """

    changes = []
    for index in df.index:
        source_id = normalize_id(source, df.at[index, 'dataset_source_id'])
        row = tags.get((source, source_id))
        if not row:
            continue
        edits = {
            'related_terms': append_delimited(
                df.at[index, 'related_terms'], program_terms(row['related_terms'])),
        }
        if row.get('assay_method', '').strip():
            edits['assay_method'] = row['assay_method'].strip()
        if (source in DISEASE_FALLBACK_SOURCES and row['primary_disease']
                and is_missing_disease(df.at[index, 'primary_disease'])):
            edits['primary_disease'] = row['primary_disease']
            edits['related_diseases'] = append_delimited(
                df.at[index, 'related_diseases'],
                split_delimited(row['related_diseases']))
        for column, new_value in edits.items():
            old_value = df.at[index, column]
            if new_value != old_value:
                df.at[index, column] = new_value
                changes.append({'source': source, 'dataset_source_id': source_id,
                                'field': column, 'old_value': old_value,
                                'new_value': new_value,
                                'iotn_file_row': row['file_row']})
    return changes


def find_missing_siblings(tags, frames):
    """Report unlisted GEO/SRA siblings; never propagate tags automatically."""

    if 'SRA' not in frames or 'GEO' not in frames:
        return []
    geo_ids = {normalize_id('GEO', v) for v in frames['GEO']['dataset_source_id']}
    missing = []
    for srp, study_links in zip(frames['SRA']['dataset_source_id'],
                                frames['SRA']['study_links']):
        srp = normalize_id('SRA', srp)
        for gse in dict.fromkeys(g.upper() for g in GEO_LINK_PATTERN.findall(study_links)):
            if gse not in geo_ids:
                continue
            has_srp, has_gse = ('SRA', srp) in tags, ('GEO', gse) in tags
            if has_srp and not has_gse:
                missing.append((f"SRA {srp}", f"GEO {gse}"))
            elif has_gse and not has_srp:
                missing.append((f"GEO {gse}", f"SRA {srp}"))
    return missing


def find_unknown_diseases(tags, frames):
    """List curated disease terms absent from the supplied primary diseases."""

    known = {term.lower() for df in frames.values()
             for cell in df['primary_disease'] for term in split_delimited(cell)}
    used = {term for (source, _), row in tags.items() if source in frames
            for col in ('primary_disease', 'related_diseases')
            for term in split_delimited(row[col])}
    return sorted(term for term in used if term.lower() not in known)


def compose_frames(frames, tags, supplements):
    """Apply the IOTN-only overlay without reading or writing source files.

    Frames and supplements must already use the packaged schema. Cached UUIDs
    survive normal-source takeover, even if the tags row is subsequently removed.
    Other supplemental metadata never overwrites normal-source metadata.

    Args:
        frames (dict): Source repository names mapped to source dataframes.
        tags (dict): Curated rows keyed by (source, normalized accession).
        supplements (dict): Source repository names mapped to additional metadata.

    Returns:
        dict: Enriched frames, coverage and field-change dataframes, warnings,
            and missing study IDs. Missing metadata is reported to the caller,
            which decides whether to warn during packaging or stop application.
    """

    result = {}
    normal_ids = {}
    errors = []
    changes = []
    unknown = find_unknown_diseases(tags, frames)
    for source, original in frames.items():
        df = original.astype(object).where(original.notna(), '').astype(str).copy()
        source_ids = df['dataset_source_id'].map(
            lambda value: normalize_id(source, value))
        normal_ids[source] = set(source_ids)
        wanted = {sid for src, sid in tags if src == source}
        cached = supplements.get(source, pd.DataFrame()).copy()
        if not cached.empty:
            cached = cached.astype(object).where(cached.notna(), '').astype(str)
            cached['dataset_source_id'] = cached['dataset_source_id'].map(
                lambda value: normalize_id(source, value))
        cached_ids = set(cached.get('dataset_source_id', []))
        absent = wanted - normal_ids[source] - cached_ids
        errors.extend(f"{source} {sid}" for sid in sorted(absent))
        involved = wanted | cached_ids
        if source_ids[source_ids.isin(involved)].duplicated().any():
            raise ValueError(f"Duplicate IOTN study IDs in normal {source} input")

        if not cached.empty:
            identities = cached.set_index('dataset_source_id')['dataset_uuid']
            for index in df.index[source_ids.isin(cached_ids)]:
                sid = source_ids.at[index]
                old_uuid, new_uuid = df.at[index, 'dataset_uuid'], identities[sid]
                if old_uuid != new_uuid:
                    df.at[index, 'dataset_uuid'] = new_uuid
                    changes.append({'source': source, 'dataset_source_id': sid,
                                    'field': 'dataset_uuid', 'old_value': old_uuid,
                                    'new_value': new_uuid,
                                    'iotn_file_row': tags.get((source, sid), {}).get('file_row', '')})
            additional = cached[cached['dataset_source_id'].isin(
                wanted - normal_ids[source])].reindex(columns=df.columns, fill_value='').copy()
            df = pd.concat([df, additional], ignore_index=True)
        if df['dataset_uuid'].duplicated().any():
            raise ValueError(f"Duplicate UUIDs after IOTN enrichment of {source}")
        changes.extend(apply_tags(df, source, tags))
        result[source] = df

    coverage = []
    for (source, sid), row in tags.items():
        status = ('not_packaged' if source not in frames else
                  'in_ins' if sid in normal_ids[source] else
                  'added' if sid in set(result[source]['dataset_source_id']) else 'unresolved')
        coverage.append({
            'iotn_file_row': row['file_row'], 'source': source,
            'dataset_source_id': sid, 'title': row.get('title', ''),
            'status': status,
            'note': 'No packaged source in this run' if status == 'not_packaged' else '',
            'iotn_version': config.IOTN_CATALOG_VERSION,
        })
    return {
        'frames': result,
        'coverage': pd.DataFrame(coverage, columns=[
            'iotn_file_row', 'source', 'dataset_source_id', 'title', 'status',
            'note', 'iotn_version']),
        'changes': pd.DataFrame(changes, columns=[
            'source', 'dataset_source_id', 'field', 'old_value', 'new_value', 'iotn_file_row']),
        'unknown_diseases': unknown,
        'sibling_warnings': find_missing_siblings(tags, result),
        'missing': errors,
    }


def save_report(df, path):
    """Save an IOTN report CSV, creating its directory when needed."""

    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)
    print(f"Saved IOTN report to {path}.")


def preserve_iotn_overlay(df, source):
    """Preserve IOTN after source standardization, before the normal TSV write.

    Args:
        df (pd.DataFrame): Fresh source records in packaged schema.
        source (str): Source repository name: dbGaP, GEO, or SRA.

    Returns:
        pd.DataFrame: Enriched source records, or the original dataframe when
            the overlay has not been initialized.
    """

    print(f"---\nChecking IOTN catalog tags for {source} datasets...")
    overlay = load_overlay()
    if overlay is None:
        print(f"NOTE: No saved IOTN overlay for {source}. "
              "Run python -m modules.apply_iotn_catalog_tags after packaging to initialize it.")
        return df
    tags = {key: row for key, row in read_iotn_tags().items() if key[0] == source}
    supplemental = overlay[overlay['dataset_source_repo'] == source]
    result = compose_frames({source: df}, tags, {source: supplemental})
    if result['missing']:
        print("WARNING: IOTN metadata is missing for " + ', '.join(result['missing'])
              + ". Run python -m modules.apply_iotn_catalog_tags after packaging.")
    counts = result['coverage']['status'].value_counts()
    added = counts.get('added', 0)
    included = counts.get('in_ins', 0) + added
    print(f"IOTN {source}: {included}/{len(tags)} catalog studies included; "
          f"additional datasets: {added}; field updates: {len(result['changes'])}.")
    return result['frames'][source]



if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    print(f"NOTICE: Function not run.\nThis is a packaging helper, not an independent gathering step. "
          f"Use the apply_iotn_catalog_tags module and/or the package_output_data module instead. "
          f"See readme for more information and IOTN tagging workflow steps.")