"""
apply_iotn_catalog.py

Overlays hand-curated IOTN Data Catalog tags onto the PACKAGED dbGaP, GEO, and
SRA dataset outputs. IOTN studies keep their real source repository (dbGaP, GEO,
or SRA); "IOTN Catalog" is never used as a dataset_source_repo.

Run this AFTER package_output_data.py, because packaging rebuilds the output
TSVs from the intermediates and discards any earlier overlay. The step is
idempotent, so it is safe to re-run on already-tagged outputs.

The input is one small curated CSV with a row per study (see the README section
"Apply IOTN Catalog Tags" for how to build it from the IOTN catalog). All of the
interpretation (networks, disease terms, version-less IDs, GEO/SRA siblings) is
done by hand in that file, so this module only applies it as written.

The workflow follows these steps:
1. Read and validate the IOTN tags CSV
2. Compare its studies against the packaged outputs to find additional IOTN
   studies that INS does not have yet
3. Gather metadata for the additional studies and append them to the outputs
    - GEO and SRA are fetched by ID from NCBI E-utilities
    - dbGaP needs a dbGaP Advanced Search CSV download that includes them
4. Tag every listed record:
    - related_terms gains the row's related_terms text
    - study_links gains the IOTN catalog URL
    - GEO/SRA records without a primary_disease take the row's primary_disease
      and related_diseases
5. Back up edited outputs, write them in place, refresh md5 hashes, and
   regenerate dbGaP subset clones so clones inherit the tags
6. Save coverage and change reports to reports/iotn/<version>/

Metadata for additional studies is cached in data/01_intermediate/iotn/ so
re-runs after a re-package reuse the same records (and the same GEO UUIDs)
without new API calls.
"""

import argparse
import os
import re
import shutil
import uuid
from datetime import datetime

import pandas as pd
from Bio import Entrez

import config
from modules.gather_dbgap_data import gather_dbgap_data
from modules.gather_geo_data import (
    extract_ftp_metadata,
    ftp_to_https,
    get_full_geo_record,
    get_geo_url,
    select_geo_ftp_fields,
)
from modules.gather_sra_data import (
    fetch_sra_metadata_for_srp,
    get_composite_uuid5,
)
from modules.gather_dbgap_subset_clones import gather_dbgap_subset_clones
from modules.package_output_data import (
    generate_md5_hash_file,
    read_csv_with_encoding_fallback,
    standardize_data,
)


DBGAP_ID_PATTERN = re.compile(r'phs\d{6}', re.IGNORECASE)

# SRA study_links include the sibling GEO series, e.g. ...geo/query/acc.cgi?acc=GSE262030
GEO_LINK_PATTERN = re.compile(r'acc=(G(?:SE|DS)\d+)', re.IGNORECASE)

# Source repo -> accepted ID format and column config datatype
SOURCES = {
    'dbGaP': {'pattern': DBGAP_ID_PATTERN, 'example': 'phs001657',
              'datatype': 'dbgap_dataset'},
    'GEO': {'pattern': re.compile(r'G(?:SE|DS)\d+', re.IGNORECASE),
            'example': 'GSE262030', 'datatype': 'geo_dataset'},
    'SRA': {'pattern': re.compile(r'[SED]RP\d+', re.IGNORECASE),
            'example': 'SRP496707', 'datatype': 'sra_dataset'},
}

# Tags CSV columns
TAGS_REQUIRED_COLS = ['dataset_source_repo', 'dataset_source_id',
                      'related_terms', 'primary_disease', 'related_diseases']
# Applied to additionally gathered studies only. Non-blank cells win
TAGS_ADDITIONAL_COLS = ['funding_source', 'dataset_doc', 'GPA']

# Sources whose primary_disease falls back to the tags file
DISEASE_FALLBACK_SOURCES = {'GEO', 'SRA'}

# Gathered GEO/SRA records use this placeholder when no disease is known
MISSING_DISEASE_VALUES = {'', 'not reported'}

REQUIRED_OUTPUT_COLS = ['dataset_source_id', 'primary_disease',
                        'related_diseases', 'related_terms', 'study_links']

# Columns required in a dbGaP Advanced Search CSV (see gather_dbgap_data)
DBGAP_CSV_REQUIRED_COLS = ['accession', 'name', 'Study Disease/Focus',
                           'Release Date', 'Ancestry (computed)',
                           'Related Terms']



# ---
# TAGS FILE

def normalize_id(source, value):
    """Standardize a study ID for matching: dbGaP versions are dropped
    (phs001657.v2.p1 -> phs001657) and GEO/SRA IDs are uppercased."""

    value = str(value).strip()
    if source == 'dbGaP':
        match = DBGAP_ID_PATTERN.search(value)
        return (match.group(0) if match else value).lower()

    return value.upper()



def read_iotn_tags(path):
    """Read and validate the curated IOTN tags CSV.

    Each row needs a dataset_source_repo (dbGaP, GEO, or SRA) and a clean,
    version-less dataset_source_id. Every problem found is reported together,
    using Excel row numbers, so the file can be fixed in one pass.

    Returns: {(source, id): row values plus 'file_row'}
    """

    df = read_csv_with_encoding_fallback(path, dtype=str, keep_default_na=False)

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
        file_row = index + 2    # header is row 1, as shown in Excel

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



def find_missing_siblings(tags, frames):
    """List GEO/SRA pairs that describe the same study (the SRA record links to
    the GEO series) where the tags file lists only one of the two. Reported so
    the curator can add the other row. Nothing is propagated automatically.

    Returns: list of (listed 'SOURCE ID', missing 'SOURCE ID')
    """

    if 'SRA' not in frames or 'GEO' not in frames:
        return []

    geo_ids = {normalize_id('GEO', v) for v in frames['GEO']['dataset_source_id']}

    missing = []
    for srp, study_links in zip(frames['SRA']['dataset_source_id'],
                                frames['SRA']['study_links']):
        srp = normalize_id('SRA', srp)
        for gse in dict.fromkeys(normalize_id('GEO', g)
                                 for g in GEO_LINK_PATTERN.findall(study_links)):
            if gse not in geo_ids:
                continue
            has_srp, has_gse = ('SRA', srp) in tags, ('GEO', gse) in tags
            if has_srp and not has_gse:
                missing.append((f"SRA {srp}", f"GEO {gse}"))
            elif has_gse and not has_srp:
                missing.append((f"GEO {gse}", f"SRA {srp}"))

    return missing



def find_unknown_diseases(tags, frames):
    """List disease terms in the tags file that no INS record uses as a
    primary_disease. Catches typos and terms outside the INS vocabulary."""

    known = {term.lower() for df in frames.values()
             for cell in df['primary_disease'] for term in split_delimited(cell)}

    used = {term for row in tags.values()
            for col in ('primary_disease', 'related_diseases')
            for term in split_delimited(row[col])}

    return sorted(term for term in used if term.lower() not in known)



# ---
# TAGGING

def split_delimited(cell):
    """Split a semicolon-delimited cell into stripped, non-empty values."""

    return [part.strip() for part in str(cell).split(';') if part.strip()]



def normalize_url(url):
    """Compare URLs ignoring case and trailing slashes."""

    return url.strip().rstrip('/').lower()



def append_delimited(cell, new_values, key=str.lower):
    """Append values missing from a semicolon-delimited cell. The cell is
    returned untouched when nothing is added. New values use the separator
    already in the cell ('; ' or ';') so existing formatting is respected."""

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
    """True when primary_disease is blank or the 'Not Reported' placeholder."""

    return str(value).strip().lower() in MISSING_DISEASE_VALUES



def apply_tags(df, source, tags):
    """Tag matching rows of a packaged dataset DataFrame in place.

    Adds the tags row's related_terms and the IOTN catalog URL to every listed
    record. For GEO/SRA records without a primary_disease, also sets
    primary_disease and related_diseases from the tags row.

    Returns: list of change dicts (source, dataset_source_id, field, old_value,
    new_value, iotn_file_row)
    """

    changes = []
    for index in df.index:
        source_id = normalize_id(source, df.at[index, 'dataset_source_id'])
        row = tags.get((source, source_id))
        if not row:
            continue

        edits = {
            'related_terms': append_delimited(
                df.at[index, 'related_terms'], split_delimited(row['related_terms'])),
            'study_links': append_delimited(
                df.at[index, 'study_links'],
                [config.IOTN_CATALOG_URL], key=normalize_url),
        }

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
                changes.append({'source': source,
                                'dataset_source_id': source_id,
                                'field': column,
                                'old_value': old_value,
                                'new_value': new_value,
                                'iotn_file_row': row['file_row']})

    return changes



# ---
# ADDITIONAL IOTN STUDY GATHERING

def configure_entrez():
    """Set NCBI E-utilities credentials from the environment (.env is loaded
    by the gather modules)."""

    Entrez.email = os.environ.get('NCBI_EMAIL', 'your-email@example.com')
    Entrez.api_key = os.environ.get('NCBI_API_KEY', '')
    Entrez.max_tries = 3
    Entrez.sleep_between_tries = 2
    if not Entrez.api_key:
        print("WARNING: No NCBI API key in use. Check readme and local .env "
              "file. NCBI E-Utilities rate will be limited.")



def plain_value(value):
    """Unwrap a Biopython Entrez element (IntegerElement, StringElement) into
    plain text. str() on these returns their repr, e.g. 'IntegerElement(6, ...)'."""

    if isinstance(value, bool) or value is None:
        return ''
    if isinstance(value, int):
        return str(int(value))
    return str.__str__(value) if isinstance(value, str) else str(value)



def fetch_geo_additional_row(accession):
    """Gather one GEO series by accession and return a row in the gathered
    GEO intermediate schema, or (None, reason) when it cannot be found.

    Mirrors gather_geo_data.py but starts from an ID instead of a PMID. There
    is no project link, so funding_source, dataset_doc, and GPA start blank
    (the tags file can supply them).
    """

    handle = Entrez.esearch(db='gds', term=f'{accession}[ACCN]', retmax=10)
    uids = Entrez.read(handle)['IdList']
    handle.close()

    summary = None
    for uid in uids:
        records = get_full_geo_record(uid)
        if records and str(records[0].get('Accession', '')).upper() == accession:
            summary = records[0]
            break
    if summary is None:
        return None, f"{accession} not found in NCBI GEO"

    ftp_link = str(summary.get('FTPLink', ''))
    ftp_metadata = {}
    if ftp_link:
        try:
            ftp_metadata = extract_ftp_metadata(ftp_link)
        except Exception as error:
            print(f"WARNING: Could not read GEO FTP metadata for {accession} "
                  f"({error}). PI_name will be blank.")
    contributors = select_geo_ftp_fields({accession: ftp_metadata})

    return {
        'dataset_uuid': str(uuid.uuid4()),
        'dataset_source_repo': 'GEO',
        'dataset_title': str(summary.get('title', '')),
        'description': str(summary.get('summary', '')),
        'dataset_source_id': accession,
        'dataset_source_url': get_geo_url(accession),
        'series_contributor': contributors.at[0, 'series_contributor'],
        'GPA': '',
        'dataset_doc': '',
        'dataset_pmid': '; '.join(plain_value(p) for p in summary.get('PubMedIds', [])),
        'funding_source': '',
        'release_date': str(summary.get('PDAT', '')),
        'limitations_for_reuse': '',
        'assay_method': str(summary.get('gdsType', '')),
        'study_type': 'Genomic Sequencing',
        'primary_disease': 'Not Reported',
        'participant_count': '',
        'sample_count': plain_value(summary.get('n_samples', '')),
        'study_links': ftp_to_https(ftp_link),
        'related_genes': '',
        'related_diseases': '',
        'related_terms': str(summary.get('taxon', '')),
    }, ''



def fetch_sra_additional_row(accession):
    """Gather one SRA study (SRP/ERP) by accession and return a row in the
    gathered SRA schema, or (None, reason) when it cannot be found. Uses the
    same one-sample-run lookup as gather_sra_data.py."""

    handle = Entrez.esearch(db='sra', term=f'{accession}[Accession]', retmax=1)
    uids = Entrez.read(handle)['IdList']
    handle.close()
    if not uids:
        return None, f"{accession} not found in NCBI SRA"

    row = fetch_sra_metadata_for_srp(accession, uids[0])
    if not row['dataset_title'] or not row['description']:
        return None, (f"{accession} is missing a title or description in "
                      f"NCBI SRA (required for SRA datasets)")

    row_df = get_composite_uuid5(pd.DataFrame([row]), ['dataset_source_id'])

    return row_df.iloc[0].astype(str).to_dict(), ''



def gather_additional_rows_by_id(ids, fetch_row):
    """Fetch each ID with fetch_row. Returns (DataFrame of found rows,
    {id: reason} for IDs that could not be gathered)."""

    configure_entrez()

    rows = []
    reasons = {}
    for accession in sorted(ids):
        print(f"Gathering {accession} from NCBI...")
        try:
            row, reason = fetch_row(accession)
        except Exception as error:
            row, reason = None, f"{accession} failed with {type(error).__name__}: {error}"
        if row is None:
            reasons[accession] = reason
        else:
            rows.append(row)

    return pd.DataFrame(rows), reasons



def gather_additional_dbgap_rows(ids):
    """Gather additional IOTN dbGaP studies from a dbGaP Advanced Search CSV
    download that includes them. Rows for other studies in the CSV are ignored.

    Returns: (DataFrame in gathered dbGaP schema, {id: reason} for missing IDs)
    """

    csv_path = config.IOTN_ADDITIONAL_DBGAP_CSV
    if not os.path.exists(csv_path):
        return pd.DataFrame(), {
            phs: f"dbGaP Advanced Search CSV not found at {csv_path}"
            for phs in ids}

    download = read_csv_with_encoding_fallback(
        csv_path, dtype=str, keep_default_na=False)
    missing_cols = [c for c in DBGAP_CSV_REQUIRED_COLS if c not in download.columns]
    if missing_cols:
        raise ValueError(f"{csv_path} is missing dbGaP Advanced Search "
                         f"columns: {', '.join(missing_cols)}")

    download['_core_phs'] = download['accession'].apply(
        lambda value: normalize_id('dbGaP', value))
    wanted = download[download['_core_phs'].isin(ids)]
    wanted = wanted.drop_duplicates('_core_phs').drop(columns='_core_phs')

    found = {normalize_id('dbGaP', value) for value in wanted['accession']}
    reasons = {phs: f"{phs} not in {csv_path}" for phs in ids - found}
    if wanted.empty:
        return pd.DataFrame(), reasons

    # Raw API caches are reused by gather_dbgap_data when present. Clear the
    # IOTN-only caches so a changed study list is never served stale results
    os.makedirs(config.IOTN_INTERMED_DIR, exist_ok=True)
    for cache in [config.IOTN_ADDITIONAL_DBGAP_META_PATH,
                  config.IOTN_ADDITIONAL_DBGAP_SSTR_PATH]:
        if os.path.exists(cache):
            os.remove(cache)

    filtered_csv = os.path.join(config.IOTN_INTERMED_DIR, 'dbgap_additional_input.csv')
    fetched_csv = os.path.join(config.IOTN_INTERMED_DIR, 'dbgap_additional_fetched.csv')
    wanted.to_csv(filtered_csv, index=False)

    gather_dbgap_data(
        filtered_csv,
        meta_path=config.IOTN_ADDITIONAL_DBGAP_META_PATH,
        sstr_path=config.IOTN_ADDITIONAL_DBGAP_SSTR_PATH,
        output_path=fetched_csv,
        meta_errors_path=config.IOTN_DBGAP_API_ERRORS,
        sstr_errors_path=config.IOTN_DBGAP_SSTR_ERRORS)

    gathered = pd.read_csv(fetched_csv, dtype=str, keep_default_na=False)

    return gathered, reasons



def load_additional_cache(path, source, ids, refresh):
    """Return cached rows for the requested IDs (empty when refreshing)."""

    if refresh or not os.path.exists(path):
        return pd.DataFrame()

    cached = pd.read_csv(path, dtype=str, keep_default_na=False)
    id_col = 'accession' if source == 'dbGaP' else 'dataset_source_id'
    wanted = cached[id_col].apply(lambda v: normalize_id(source, v)).isin(ids)

    return cached[wanted]



def gather_additional_studies(source, ids, refresh=False):
    """Gather metadata for IOTN studies missing from a source's output.

    Previously gathered rows come from the IOTN intermediate cache, so
    re-running after a re-package makes no new API calls.

    Returns: (DataFrame in the source's gathered schema, {id: reason} for
    studies that could not be gathered)
    """

    cache_path = {
        'GEO': config.IOTN_ADDITIONAL_GEO_PATH,
        'SRA': config.IOTN_ADDITIONAL_SRA_PATH,
        'dbGaP': config.IOTN_ADDITIONAL_DBGAP_PATH,
    }[source]
    id_col = 'accession' if source == 'dbGaP' else 'dataset_source_id'

    cached = load_additional_cache(cache_path, source, ids, refresh)
    cached_ids = {normalize_id(source, v) for v in cached.get(id_col, [])}
    to_fetch = set(ids) - cached_ids

    reasons = {}
    new_rows = pd.DataFrame()
    if to_fetch:
        if source == 'GEO':
            new_rows, reasons = gather_additional_rows_by_id(
                to_fetch, fetch_geo_additional_row)
        elif source == 'SRA':
            new_rows, reasons = gather_additional_rows_by_id(
                to_fetch, fetch_sra_additional_row)
        else:
            new_rows, reasons = gather_additional_dbgap_rows(to_fetch)

    gathered = pd.concat([cached, new_rows], ignore_index=True)
    if len(new_rows) > 0:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        previous = (pd.read_csv(cache_path, dtype=str, keep_default_na=False)
                    if os.path.exists(cache_path) else pd.DataFrame())
        pd.concat([previous, new_rows], ignore_index=True).drop_duplicates(
            id_col, keep='last').to_csv(cache_path, index=False)

    return gathered, reasons



def standardize_additional_rows(additional_df, source, output_columns, tags):
    """Format gathered rows exactly like packaged rows of the same source
    (without touching production files), match the output's columns, and fill
    the tags file's optional funding_source, dataset_doc, and GPA values."""

    standardized = standardize_data(
        additional_df.copy(), config.COLUMN_CONFIGS, SOURCES[source]['datatype'])

    # Packaging writes int columns as nullable ints. Match the all-text frame
    standardized = standardized.astype(object).where(standardized.notna(), '')
    standardized = standardized.astype(str)

    missing = set(output_columns) - set(standardized.columns)
    if missing:
        print(f"WARNING: Additional IOTN rows lack {', '.join(sorted(missing))} "
              f"for {source}. These will be blank.")

    standardized = standardized.reindex(columns=output_columns, fill_value='')

    for index in standardized.index:
        source_id = normalize_id(source, standardized.at[index, 'dataset_source_id'])
        row = tags.get((source, source_id), {})
        for column in TAGS_ADDITIONAL_COLS:
            if row.get(column) and column in standardized.columns:
                standardized.at[index, column] = row[column]

    return standardized



# ---
# FILES AND REPORTS

def get_target_files():
    """Locate the packaged output file to edit for each source. Curated clean
    files are preferred when they exist, as in package_output_data.py."""

    def prefer_curated(curated_path, plain_path):
        return curated_path if os.path.exists(curated_path) else plain_path

    return {
        'dbGaP': prefer_curated(config.DBGAP_OUTPUT_CURATED_CLEANED,
                                config.DBGAP_OUTPUT_PATH),
        'GEO': config.GEO_OUTPUT_PATH,
        'SRA': prefer_curated(config.SRA_OUTPUT_CURATED_CLEANED,
                              config.SRA_OUTPUT_PATH),
    }



def read_output_tsv(path):
    """Read a packaged output TSV as all-text so values round-trip unchanged."""

    df = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False,
                     encoding='utf-8')

    missing = [col for col in REQUIRED_OUTPUT_COLS if col not in df.columns]
    if missing:
        raise ValueError(f"{path} is missing columns: {', '.join(missing)}")

    return df



def write_output_tsv(df, path):
    """Write a packaged output TSV exactly as package_output_data.py does."""

    df.to_csv(path, sep='\t', index=False, encoding='utf-8')



def backup_file(path, stamp):
    """Copy a file to the IOTN backup directory before it is edited."""

    os.makedirs(config.IOTN_BACKUP_DIR, exist_ok=True)
    backup_path = os.path.join(config.IOTN_BACKUP_DIR,
                               f"{stamp}_{os.path.basename(path)}")
    shutil.copy2(path, backup_path)

    return backup_path



def save_report(df, path):
    """Save a report CSV, creating its directory."""

    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path, index=False)



# ---
# MAIN WORKFLOW

def apply_iotn_catalog(dry_run=False, fetch_additional=True,
                       refresh_additional=False, regenerate_clones=True):
    """Gather additional IOTN studies and tag dbGaP/GEO/SRA outputs.

    Args:
        dry_run: Compute everything and save reports, but do not edit any
            data/02_output file. Metadata for additional studies is still
            fetched and cached in data/01_intermediate/iotn/.
        fetch_additional: Gather metadata for IOTN studies missing from INS.
            False skips all external calls (cached rows are still ignored).
        refresh_additional: Ignore cached metadata and gather it again.
        regenerate_clones: Rerun dbGaP subset clone generation after the dbGaP
            output changes.

    Returns:
        dict with counts and the change/coverage DataFrames for inspection
    """

    print(f"\n---\nIOTN CATALOG OVERLAY{' (DRY RUN)' if dry_run else ''}:\n"
          f"Tagging dbGaP, GEO, and SRA datasets with IOTN catalog info...\n---\n")

    tags = read_iotn_tags(config.IOTN_TAGS_CSV)
    print(f"Read {len(tags)} IOTN studies from {config.IOTN_TAGS_CSV}")

    # Load packaged outputs
    target_files = get_target_files()
    frames = {}
    for source, path in target_files.items():
        if os.path.exists(path):
            frames[source] = read_output_tsv(path)
            print(f"Loaded {len(frames[source])} {source} datasets from {path}")
        else:
            print(f"WARNING: No packaged {source} file at {path}. "
                  f"{source} datasets will not be tagged.")

    initial_ids = {source: {normalize_id(source, v)
                            for v in df['dataset_source_id']}
                   for source, df in frames.items()}
    initial_counts = {source: len(df) for source, df in frames.items()}

    # Find and gather additional IOTN studies
    iotn_ids = {source: {sid for (src, sid) in tags if src == source}
                for source in SOURCES}
    additional = {source: iotn_ids[source] - initial_ids.get(source, set())
                  for source in SOURCES}
    reasons = {}
    for source, ids in additional.items():
        if ids and source not in frames:
            reasons.update({(source, i): 'no packaged output file' for i in ids})
        elif ids and not fetch_additional:
            reasons.update({(source, i): 'skipped (--skip-fetch)' for i in ids})
        elif ids:
            print(f"\n{len(ids)} {source} IOTN studies are not in INS: "
                  f"{', '.join(sorted(ids))}")
            gathered, failed = gather_additional_studies(
                source, ids, refresh_additional)
            reasons.update({(source, i): r for i, r in failed.items()})
            if len(gathered) > 0:
                new_rows = standardize_additional_rows(
                    gathered, source, list(frames[source].columns), tags)
                frames[source] = pd.concat([frames[source], new_rows],
                                           ignore_index=True)

    final_ids = {source: {normalize_id(source, v)
                          for v in df['dataset_source_id']}
                 for source, df in frames.items()}

    # Check terms against INS before tagging adds the file's own values
    unknown = find_unknown_diseases(tags, frames)

    # Tag records
    changes = []
    for source, df in frames.items():
        changes += apply_tags(df, source, tags)
    changes_df = pd.DataFrame(
        changes, columns=['source', 'dataset_source_id', 'field',
                          'old_value', 'new_value', 'iotn_file_row'])

    # Reports: one coverage row per tags-file row
    coverage_rows = []
    for (source, source_id), row in tags.items():
        if source_id in initial_ids.get(source, set()):
            status, note = 'in_ins', ''
        elif source_id in final_ids.get(source, set()):
            status, note = 'added', ''
        else:
            status = 'unresolved'
            note = reasons.get((source, source_id), 'not gathered')
        coverage_rows.append({'iotn_file_row': row['file_row'], 'source': source,
                              'dataset_source_id': source_id,
                              'title': row.get('title', ''),
                              'status': status, 'note': note})
    coverage_df = pd.DataFrame(
        coverage_rows, columns=['iotn_file_row', 'source', 'dataset_source_id',
                                'title', 'status', 'note'])
    save_report(coverage_df, config.IOTN_COVERAGE_REPORT)
    save_report(changes_df, config.IOTN_CHANGES_REPORT)

    # Curator checks (report only)
    siblings = find_missing_siblings(tags, frames)
    if siblings:
        print("\nWARNING: These GEO/SRA records describe the same study but only "
              "one is in the IOTN tags file. Add a row for the other if it "
              "should be tagged too:")
        for listed, absent in siblings:
            print(f"  - {listed} is listed, {absent} is not")
    if unknown:
        print(f"\nNOTE: Disease terms in the IOTN tags file that INS does not "
              f"use as a primary_disease anywhere (check for typos): "
              f"{', '.join(unknown)}")

    # Summary
    print(f"\n{'='*60}\n  IOTN Catalog Overlay Summary\n{'='*60}")
    for source, df in frames.items():
        source_changes = changes_df[changes_df['source'] == source]
        print(f"  {source:<6} records: {initial_counts[source]:>5} -> {len(df):>5}"
              f" | records edited: {source_changes['dataset_source_id'].nunique():>3}"
              f" | fields edited: {len(source_changes):>3}")
    not_in_ins = coverage_df[coverage_df['status'] != 'in_ins']
    unresolved = coverage_df[coverage_df['status'] == 'unresolved']
    print(f"  Additional IOTN studies: {len(not_in_ins)} found, "
          f"{len(not_in_ins) - len(unresolved)} added, {len(unresolved)} unresolved")
    for _, study in unresolved.iterrows():
        print(f"    - {study['source']} {study['dataset_source_id']}: {study['note']}")
    print(f"  Reports saved in {config.IOTN_REPORTS_DIR}\n{'='*60}")

    result = {'changes': changes_df, 'coverage': coverage_df,
              'sibling_warnings': siblings, 'unknown_diseases': unknown,
              'initial_counts': initial_counts,
              'final_counts': {s: len(df) for s, df in frames.items()}}

    if dry_run:
        print("\nDry run complete. No output files were changed.")
        return result

    # Write only files that changed, backing up each first
    stamp = datetime.now().strftime('%Y%m%d-%H%M%S')
    written = []
    for source, df in frames.items():
        if initial_counts[source] == len(df) and \
                changes_df[changes_df['source'] == source].empty:
            print(f"No changes for {source}. {target_files[source]} untouched.")
            continue
        backup_path = backup_file(target_files[source], stamp)
        write_output_tsv(df, target_files[source])
        written.append(source)
        print(f"Saved {source} datasets to {target_files[source]} "
              f"(backup: {backup_path})")

    if {'GEO', 'SRA'} & set(written):
        generate_md5_hash_file(config.OUTPUT_GATHERED_DIR)

    if 'dbGaP' in written and regenerate_clones:
        if os.path.exists(config.DBGAP_OUTPUT_CURATED_CLEANED):
            gather_dbgap_subset_clones()
        else:
            print("NOTE: No curated clean dbGaP file, so subset clones were "
                  "not regenerated.")

    print(f"\nSuccess! IOTN catalog overlay complete.\n")

    return result



def parse_args(argv=None):
    """Parse command line options."""

    parser = argparse.ArgumentParser(
        description="Tag packaged dbGaP/GEO/SRA outputs with IOTN catalog info "
                    "and gather IOTN studies missing from INS.")
    parser.add_argument('--dry-run', action='store_true',
                        help="Save reports only. Do not edit data/02_output.")
    parser.add_argument('--skip-fetch', action='store_true',
                        help="Do not gather additional IOTN studies (no API calls).")
    parser.add_argument('--refresh-additional', action='store_true',
                        help="Ignore cached metadata for additional IOTN studies "
                             "and gather it again.")
    parser.add_argument('--skip-clones', action='store_true',
                        help="Do not regenerate dbGaP subset clones.")

    return parser.parse_args(argv)



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    args = parse_args()
    apply_iotn_catalog(dry_run=args.dry_run,
                       fetch_additional=not args.skip_fetch,
                       refresh_additional=args.refresh_additional,
                       regenerate_clones=not args.skip_clones)
