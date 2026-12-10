"""
gather_vivli_data.py
2026-12-10 ZD

This module defines primary function gather_vivli_data that will process a CSV
of clinical studies downloaded from the Vivli search page
(https://search.vivli.org/). The intermediate vivli_datasets.csv will then be
finalized with `package_output_data.py` into a TSV ready for loading within INS.

Note: The "gather" filename is used for consistency with other modules that
handle input data. No API calls are made; all metadata comes from the CSV.

"""

import os
import re
import uuid

import pandas as pd

import config
from modules.gather_cedcd_data import clean_newlines


# Namespace shared with other INS datasets for deterministic UUID5 values
UUID_NAMESPACE = uuid.UUID('12345678-1234-5678-1234-567812345678')

# Vivli joins list items with bare commas, but items can contain ", " themselves
# (e.g. "Anemia, Aplastic"). Only split on commas without a following space
LIST_SEPARATOR = re.compile(r',(?! )')

# Patterns for "Ages Eligible For Study" values
AGE_RANGE = re.compile(r'(\d+) Years? to (\d+) Years?')
AGE_MINIMUM = re.compile(r'(\d+) Years? and older')
AGE_MAXIMUM = re.compile(r'(\d+) Years? and younger')

# Columns of the intermediate CSV in INS dataset order
DATASET_COLUMNS = [
    'type', 'dataset_uuid', 'dataset_source_repo', 'dataset_title',
    'description', 'dataset_source_id', 'dataset_source_url', 'PI_name', 'GPA',
    'dataset_doc', 'dataset_pmid', 'funding_source', 'release_date',
    'limitations_for_reuse', 'assay_method', 'study_type', 'primary_disease',
    'participant_count', 'sample_count', 'study_links', 'related_genes',
    'related_diseases', 'related_terms', 'dataset_minimum_age_at_baseline',
    'dataset_maximum_age_at_baseline',
]



def split_vivli_list(value):
    """Convert a comma-joined Vivli list into a semicolon-separated INS list.

    Args:
        value (str): Comma-joined list from the Vivli CSV

    Returns:
        str: Unique, stripped items joined by semicolons
    """

    items = [item.strip() for item in LIST_SEPARATOR.split(value)]

    return ';'.join(dict.fromkeys(item for item in items if item))



def parse_eligible_ages(value):
    """Get minimum and maximum ages in years from a Vivli eligibility range.

    Args:
        value (str): Ages Eligible For Study value, e.g. "18 Years to 60 Years"

    Returns:
        tuple: (minimum, maximum) ages as ints. Open bounds are None
    """

    value = value.strip()
    if match := AGE_RANGE.fullmatch(value):
        return int(match[1]), int(match[2])
    if match := AGE_MINIMUM.fullmatch(value):
        return int(match[1]), None
    if match := AGE_MAXIMUM.fullmatch(value):
        return None, int(match[1])
    if value:
        print(f"WARNING: Unrecognized Ages Eligible For Study value: {value!r}")

    return None, None



def gather_vivli_data():
    """Process a CSV of Vivli studies into an intermediate CSV for INS.

    Input and output filepaths are handled in config.py
    """

    print(f"\n---\nDATASETS - VIVLI:\n"
          f"Processing Vivli study data...\n---\n")

    # Define paths from config
    input_csv = config.VIVLI_INPUT_CSV
    output_csv = config.VIVLI_INTERMED_CSV

    # Load input CSV downloaded from the Vivli search page
    df_raw = pd.read_csv(input_csv, dtype=str, keep_default_na=False)
    print(f"Loaded Vivli study data from {input_csv}")

    # Clean newlines and hidden returns from description (and other cols)
    df_raw = clean_newlines(df_raw)

    df = pd.DataFrame(index=df_raw.index, columns=DATASET_COLUMNS, dtype=object)

    # Add hard-coded values. Fields not provided by Vivli are left blank
    df[:] = ''
    df['type'] = 'vivli_dataset'
    df['dataset_source_repo'] = 'Vivli'
    df['primary_disease'] = 'Not Reported'

    # Map Vivli fields
    df['dataset_source_id'] = df_raw['NCTID']
    df['dataset_title'] = df_raw['Title']
    df['description'] = df_raw['Brief Summary']
    df['dataset_source_url'] = df_raw['VivliURL']
    df['funding_source'] = df_raw['Lead Sponsor Agency']
    df['release_date'] = df_raw['Study Posted Date']
    df['limitations_for_reuse'] = df_raw[
        ['Data Accessibility', 'Additional Information']].apply(
            lambda row: ' '.join(value.strip() for value in row if value.strip()),
            axis=1)
    df['related_diseases'] = df_raw['Condition or Disease'].map(split_vivli_list)
    df['related_terms'] = df_raw['Intervention/Treatment'].map(split_vivli_list)

    # A listed trial phase identifies interventional studies
    has_phase = ~df_raw['Phase'].isin(['', 'None'])
    df.loc[has_phase, 'study_type'] = 'Clinical Trial'

    # Vivli lists 0 enrolled when enrollment is unknown
    enrolled = pd.to_numeric(df_raw['Number Enrolled'], errors='coerce')
    df['participant_count'] = enrolled.where(enrolled > 0).astype('Int64')

    # Eligibility limits are used as the ages at baseline
    ages = df_raw['Ages Eligible For Study'].map(parse_eligible_ages)
    df['dataset_minimum_age_at_baseline'] = pd.array(
        [age[0] for age in ages], dtype='Int64')
    df['dataset_maximum_age_at_baseline'] = pd.array(
        [age[1] for age in ages], dtype='Int64')

    # Combine Vivli DOI, registry, and repository links
    links = (df_raw['Primary DOI'] + ',' + df_raw['Primary Registry URL']
             + ',' + df_raw['Other Resources for Study'])
    df['study_links'] = links.map(split_vivli_list)

    # Use stable NCT IDs so UUIDs persist across downloads
    df['dataset_uuid'] = df['dataset_source_id'].map(
        lambda nct_id: str(uuid.uuid5(UUID_NAMESPACE, f"Vivli||{nct_id}")))

    # Make output directories if they don't exist
    os.makedirs(os.path.dirname(output_csv), exist_ok=True)

    # Save output
    df.to_csv(output_csv, index=False)

    print(f"\n\nSuccess! Vivli studies saved to {output_csv}.\n"
          f"Total Vivli dataset records:    {len(df)}")

    return df



# Run module as a standalone script when called directly
if __name__ == "__main__":

    print(f"Running {os.path.basename(__file__)} as standalone module...")

    gather_vivli_data()
