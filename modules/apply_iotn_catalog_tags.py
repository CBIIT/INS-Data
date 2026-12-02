"""
apply_iotn_catalog_tags.py
2026-11-30

This module applies hand-curated IOTN Data Catalog tags to packaged dbGaP,
GEO, and SRA datasets. Studies retain their original source repository.

The workflow follows these steps:
    1. Load curated tags and the current packaged dataset TSVs
    2. Reuse saved additional metadata and gather any remaining missing studies
    3. Append labeled program terms, curated assay methods, and missing GEO/SRA diseases
    4. Save untagged additional metadata for reuse during later packaging
    5. Back up changed TSVs and atomically replace them with tagged outputs
    6. Regenerate clones and checksums, scan final TSVs, then publish reports

Run this module AFTER package_output_data.py to initialize IOTN or gather
newly missing studies. Run packaging first when revising or removing tags;
this application is additive. Normal source intermediates are not inspected.

Input:
    - config.IOTN_TAGS_CSV  (one curated row per study)
    - Packaged dbGaP, GEO, and SRA TSVs, preferring curated clean outputs
    - config.IOTN_OVERLAY_PATH  (saved additional metadata, when available)
    - config.IOTN_ADDITIONAL_DBGAP_CSV  (needed for missing dbGaP studies)
    - NCBI metadata for missing GEO/SRA studies

Output:
    - Updated source TSVs and backups of changed files
    - config.IOTN_OVERLAY_PATH  (untagged additional metadata and stable UUIDs)
    - IOTN coverage, field-change, and API error reports
    - Updated curated dbGaP subset clones and gathered-output checksums
"""

import os
import shutil
import uuid
from datetime import datetime
from tempfile import TemporaryDirectory

import pandas as pd
from Bio import Entrez

import config
from modules import preserve_iotn_overlay as iotn
from modules.gather_dbgap_data import gather_dbgap_data
from modules.gather_dbgap_subset_clones import gather_dbgap_subset_clones
from modules.gather_geo_data import (
    extract_ftp_metadata, ftp_to_https, get_full_geo_record, get_geo_url,
    select_geo_ftp_fields,
)
from modules.gather_sra_data import fetch_sra_metadata_for_srp, get_composite_uuid5
from modules.package_output_data import (
    read_csv_with_encoding_fallback, standardize_data, generate_md5_hash_file,
    run_output_character_qa,
)


DBGAP_CSV_REQUIRED_COLS = ['accession', 'name', 'Study Disease/Focus',
                          'Release Date', 'Ancestry (computed)', 'Related Terms']


def configure_entrez():
    """Configure the shared NCBI client from environment credentials."""

    Entrez.email = os.environ.get('NCBI_EMAIL', 'your-email@example.com')
    Entrez.api_key = os.environ.get('NCBI_API_KEY', '')
    Entrez.max_tries = 3
    Entrez.sleep_between_tries = 2
    if not Entrez.api_key:
        print("WARNING: No NCBI API key in use. NCBI E-Utilities rate will be limited.")


def plain_value(value):
    """Unwrap Biopython scalar elements rather than serializing their repr."""

    if isinstance(value, bool) or value is None:
        return ''
    if isinstance(value, int):
        return str(int(value))
    return str.__str__(value) if isinstance(value, str) else str(value)


def fetch_geo_additional_row(accession):
    """Gather one GEO study in the normal gathered-data schema.

    Returns:
        tuple: A metadata dict and an empty reason, or (None, reason) when
            the accession cannot be found in NCBI GEO.
    """

    handle = Entrez.esearch(db='gds', term=f'{accession}[ACCN]', retmax=10)
    try:
        uids = Entrez.read(handle)['IdList']
    finally:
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
        except (OSError, ValueError) as error:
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
        'GPA': '', 'dataset_doc': '',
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
        'related_genes': '', 'related_diseases': '',
        'related_terms': str(summary.get('taxon', '')),
    }, ''


def fetch_sra_additional_row(accession):
    """Gather one SRA study with its deterministic dataset UUID.

    Returns:
        tuple: A metadata dict and an empty reason, or (None, reason) when
            the study is absent or lacks a title or description.
    """

    handle = Entrez.esearch(db='sra', term=f'{accession}[Accession]', retmax=1)
    try:
        uids = Entrez.read(handle)['IdList']
    finally:
        handle.close()
    if not uids:
        return None, f"{accession} not found in NCBI SRA"
    row = fetch_sra_metadata_for_srp(accession, uids[0])
    if not row['dataset_title'] or not row['description']:
        return None, f"{accession} is missing a title or description in NCBI SRA"
    row_df = get_composite_uuid5(pd.DataFrame([row]), ['dataset_source_id'])
    return row_df.iloc[0].astype(str).to_dict(), ''


def gather_additional_rows_by_id(ids, fetch_row):
    """Gather requested accessions and report individual API failures.

    Args:
        ids (set): Study accessions to gather.
        fetch_row (callable): GEO/SRA fetcher returning (metadata, reason).

    Returns:
        tuple: A dataframe of gathered rows and a dict of failure reasons
            keyed by accession.
    """

    configure_entrez()
    rows, reasons = [], {}
    for accession in sorted(ids):
        print(f"Gathering {accession} from NCBI...")
        try:
            row, reason = fetch_row(accession)
        except (OSError, ValueError, RuntimeError) as error:
            row, reason = None, f"{accession} failed with {type(error).__name__}: {error}"
        if row is None:
            print(f"WARNING: {reason}")
            reasons[accession] = reason
        else:
            rows.append(row)
    return pd.DataFrame(rows), reasons


def gather_additional_dbgap_rows(ids):
    """Gather requested dbGaP studies from an Advanced Search download.

    Raw API JSONs are retained in config.IOTN_INTERMED_DIR and reused when
    present. Filtered input and fetched CSV use a temporary folder removed
    on completion or error. API error reports are retained in the configured
    IOTN reports directory.

    Args:
        ids (set): Short phs accessions to gather.

    Returns:
        tuple: A dataframe in the gathered dbGaP schema and a dict of
            reasons for accessions missing from the download.
    """

    csv_path = config.IOTN_ADDITIONAL_DBGAP_CSV
    if not os.path.exists(csv_path):
        return pd.DataFrame(), {
            phs: f"dbGaP Advanced Search CSV not found at {csv_path}" for phs in ids}
    download = read_csv_with_encoding_fallback(csv_path, dtype=str, keep_default_na=False)
    missing_cols = [c for c in DBGAP_CSV_REQUIRED_COLS if c not in download.columns]
    if missing_cols:
        raise ValueError(f"{csv_path} is missing dbGaP Advanced Search "
                         f"columns: {', '.join(missing_cols)}")
    download['_core_phs'] = download['accession'].map(
        lambda value: iotn.normalize_id('dbGaP', value))
    wanted = download[download['_core_phs'].isin(ids)]
    wanted = wanted.drop_duplicates('_core_phs').drop(columns='_core_phs')
    found = {iotn.normalize_id('dbGaP', value) for value in wanted['accession']}
    reasons = {phs: f"{phs} not in {csv_path}" for phs in ids - found}
    if wanted.empty:
        return pd.DataFrame(), reasons
    os.makedirs(config.IOTN_INTERMED_DIR, exist_ok=True)
    with TemporaryDirectory(prefix='.iotn-dbgap-', dir=config.IOTN_INTERMED_DIR) as work_dir:
        filtered_csv = os.path.join(work_dir, 'dbgap_additional_input.csv')
        fetched_csv = os.path.join(work_dir, 'dbgap_additional_fetched.csv')
        wanted.to_csv(filtered_csv, index=False)
        gather_dbgap_data(
            filtered_csv,
            meta_path=os.path.join(config.IOTN_INTERMED_DIR, 'dbgap_study_metadata.json'),
            sstr_path=os.path.join(config.IOTN_INTERMED_DIR, 'dbgap_sstr.json'),
            output_path=fetched_csv,
            meta_errors_path=config.IOTN_DBGAP_API_ERRORS,
            sstr_errors_path=config.IOTN_DBGAP_SSTR_ERRORS)
        gathered = pd.read_csv(fetched_csv, dtype=str, keep_default_na=False)
    return gathered, reasons


def get_target_files():
    """Use configured packaged outputs; no source intermediate is inspected."""

    return {
        'dbGaP': (config.DBGAP_OUTPUT_CURATED_CLEANED
                  if os.path.exists(config.DBGAP_OUTPUT_CURATED_CLEANED)
                  else config.DBGAP_OUTPUT_PATH),
        'GEO': config.GEO_OUTPUT_PATH,
        'SRA': (config.SRA_OUTPUT_CURATED_CLEANED
                if os.path.exists(config.SRA_OUTPUT_CURATED_CLEANED)
                else config.SRA_OUTPUT_PATH),
    }


def save_overlay(overlay):
    """Validate and atomically save untagged additional metadata for reuse."""

    overlay = iotn.validate_overlay(overlay)
    with iotn.staged_outputs([config.IOTN_OVERLAY_PATH]) as staged:
        overlay.to_csv(staged[config.IOTN_OVERLAY_PATH], sep='\t', index=False, encoding='utf-8')
    print(f"Saved {len(overlay)} additional datasets to {config.IOTN_OVERLAY_PATH}.")


def apply_iotn_catalog_tags():
    """Apply curated IOTN tags and gather studies absent from packaged outputs.

    Existing additional metadata is reused, not fetched again. Failed
    gathering stops the application before TSVs or the overlay are replaced.
    Input, output, backup, and report paths are configured in config.py.

    Returns:
        dict: Updated source frames, coverage and field-change dataframes,
            sibling/disease warnings, and missing study IDs.

    Raises:
        FileNotFoundError: If required input files or all source TSVs are absent.
        ValueError: If input schemas or dataset identities are invalid.
        RuntimeError: If required additional metadata could not be gathered.
    """

    print("\n---\nIOTN CATALOG TAGS:\n"
          "Applying curated tags to packaged datasets...\n---\n")

    tags = iotn.read_iotn_tags()
    print(f"Loaded {len(tags)} curated IOTN studies from {config.IOTN_TAGS_CSV}")
    paths = {source: path for source, path in get_target_files().items()
             if os.path.exists(path)}
    if not paths:
        raise FileNotFoundError("No packaged dbGaP/GEO/SRA TSVs found. Run packaging first.")
    frames = {source: pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
              for source, path in paths.items()}
    for source, frame in frames.items():
        print(f"Loaded {len(frame)} {source} datasets from {paths[source]}")
    for source in iotn.SOURCES:
        if source not in frames:
            print(f"WARNING: No packaged {source} TSV found. This source will not be tagged.")

    overlay = iotn.load_overlay()
    published_additions = {}
    if overlay is None:
        # Earlier releases marked tagged rows with the catalog link instead of program labels.
        catalog_url = iotn.normalize_url(config.IOTN_CATALOG_URL)
        if any(df['related_terms'].map(iotn.has_program_terms).any()
               or df['study_links'].map(
                   lambda value: catalog_url in
                   {iotn.normalize_url(link) for link in iotn.split_delimited(value)}).any()
               for df in frames.values()):
            raise ValueError("IOTN-tagged outputs exist but the saved overlay is missing. "
                             "Restore it, or run packaging before initializing IOTN again.")
        overlay = pd.DataFrame(columns=iotn.OVERLAY_COLUMNS)
        print("No saved IOTN overlay found. Initializing additional metadata.")
    else:
        print(f"Loaded {len(overlay)} saved additional datasets from {config.IOTN_OVERLAY_PATH}")

    print("---\nChecking for additional IOTN studies...")
    reasons = {}
    for source, frame in frames.items():
        present = {iotn.normalize_id(source, sid) for sid in frame['dataset_source_id']}
        saved = set(overlay.loc[overlay['dataset_source_repo'] == source, 'dataset_source_id'])
        if saved & present:
            added = iotn.read_published_additions(paths[source])
            if added is None:
                raise ValueError(f"Missing IOTN provenance {iotn.additions_path(paths[source])}. "
                                 f"Repackage {source} from source inputs before standalone tagging.")
            published_additions[source] = added
        missing = {sid for repo, sid in tags if repo == source} - present - saved
        if not missing:
            print(f"No additional {source} studies need gathering.")
            continue
        print(f"Gathering {len(missing)} additional {source} studies...")
        if source == 'dbGaP':
            raw, failed = gather_additional_dbgap_rows(missing)
        else:
            raw, failed = gather_additional_rows_by_id(
                missing, fetch_geo_additional_row if source == 'GEO' else fetch_sra_additional_row)
        reasons.update({(source, sid): reason for sid, reason in failed.items()})
        if not raw.empty:
            extra = standardize_data(raw, config.COLUMN_CONFIGS, iotn.SOURCES[source]['datatype'])
            extra = iotn.validate_overlay(extra)
            if (not extra['dataset_source_repo'].eq(source).all()
                    or not set(extra['dataset_source_id']) <= missing):
                raise ValueError(f"Unexpected study IDs or repository returned for {source}")
            overlay = pd.concat([overlay, extra], ignore_index=True).fillna('')
    overlay = iotn.validate_overlay(overlay)

    print("---\nApplying IOTN catalog tags...")
    supplements = {source: overlay[overlay['dataset_source_repo'] == source] for source in frames}
    result = iotn.compose_frames(frames, tags, supplements, published_additions)
    coverage = result['coverage']
    for index, row in coverage[coverage['status'] == 'unresolved'].iterrows():
        coverage.at[index, 'note'] = reasons.get(
            (row['source'], row['dataset_source_id']), 'Metadata could not be gathered')
    stamp = datetime.now().strftime('%Y%m%d-%H%M%S-%f')
    if result['missing']:
        diagnostic = os.path.join(config.IOTN_REPORTS_DIR, 'failed_attempts', stamp + '.csv')
        unresolved = coverage[coverage['status'] == 'unresolved']
        with iotn.staged_outputs([diagnostic]) as staged:
            unresolved.to_csv(staged[diagnostic], index=False)
        raise RuntimeError(f"IOTN application incomplete; outputs and saved overlay unchanged. "
                           f"See {diagnostic}:\n" + unresolved.to_string(index=False))
    for listed, missing in result['sibling_warnings']:
        print(f"WARNING: IOTN lists {listed} but not its sibling {missing}.")
    if result['unknown_diseases']:
        print("NOTE: IOTN disease terms not used as primary diseases in the packaged inputs: "
              + ', '.join(result['unknown_diseases']))
    save_overlay(overlay)
    for source, frame in result['frames'].items():
        changed = not frame.equals(frames[source])
        added = set(coverage.loc[(coverage.source == source) & (coverage.status == 'added'),
                                 'dataset_source_id'])
        # Standalone is additive: an unlisted supplement can still be in this TSV.
        if source in published_additions:
            added.update(published_additions[source] & {
                iotn.normalize_id(source, sid) for sid in frames[source]['dataset_source_id']})
        if changed:
            os.makedirs(config.IOTN_BACKUP_DIR, exist_ok=True)
            backup_path = os.path.join(
                config.IOTN_BACKUP_DIR, f'{stamp}_{os.path.basename(paths[source])}')
            shutil.copy2(paths[source], backup_path)
        iotn.write_dataset(frame, paths[source], added, changed=changed)
        if changed:
            print(f"Saved {source} datasets to {paths[source]} (backup: {backup_path})")
        else:
            print(f"No changes for {source}. Packaged TSV left unchanged.")
    qa_files = [(iotn.SOURCES[source]['datatype'], path) for source, path in paths.items()]
    if paths.get('dbGaP') == config.DBGAP_OUTPUT_CURATED_CLEANED:
        clone_path = config.DBGAP_SUBSET_CLONES_OUTPUT_PATH
        with iotn.staged_outputs([clone_path]) as staged:
            gather_dbgap_subset_clones(output_path=staged[clone_path])
        qa_files.append(('dbgap_dataset', clone_path))
    if {'GEO', 'SRA'} & set(paths):
        generate_md5_hash_file(config.OUTPUT_GATHERED_DIR)
    summary, details = run_output_character_qa(qa_files, config.COLUMN_CONFIGS,
                                               config.IOTN_QA_SUMMARY, config.IOTN_QA_DETAILS,
                                               save_reports=False)
    reports = [config.IOTN_COVERAGE_REPORT, config.IOTN_CHANGES_REPORT,
               config.IOTN_QA_SUMMARY, config.IOTN_QA_DETAILS]
    with iotn.staged_outputs(reports) as staged:
        summary.to_csv(staged[config.IOTN_QA_SUMMARY], index=False, encoding='utf-8-sig')
        details.to_csv(staged[config.IOTN_QA_DETAILS], index=False, encoding='utf-8-sig')
        coverage.to_csv(staged[config.IOTN_COVERAGE_REPORT], index=False)
        result['changes'].to_csv(staged[config.IOTN_CHANGES_REPORT], index=False)
    print(f"\n{'='*60}\n  IOTN Catalog Tags Summary\n{'='*60}")
    for source, frame in result['frames'].items():
        changes = result['changes'][result['changes']['source'] == source]
        print(f"  {source:<6} records: {len(frames[source]):>5} -> {len(frame):>5}"
              f" | fields updated: {len(changes):>3}")
    print(f"  Coverage: {coverage['status'].value_counts().to_dict()}")
    print(f"  Reports saved in {config.IOTN_REPORTS_DIR}\n{'='*60}")
    print(f"\nRetain {config.IOTN_OVERLAY_PATH}; subsequent packaging reuses it offline.")
    print("\nSuccess! IOTN catalog tag application complete.\n")
    return result


if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    apply_iotn_catalog_tags()
