"""
main.py
2023-07-26 ZD

Main function for INS-Data gathering processes intended to be run as a 
single command. 

Inputs required:
- Curated Qualtrics CSV of Key Programs
- iCite database download for publication details
- Reviewed and corrected list of invalid NOFOs/Awards (Optional)
- All other inputs are gathered via API

Ouputs generated:
- data/01_intermediate/
    - CSVs for all gathered data types, including programs, publications, 
    grants, and projects. These will be passed through data packaging before 
    INS ingestion.
    - Additional CSV outputs and checkpoint files gathered during the process. 
    These are useful for troubleshooting and validation.

- data/02_output/
    - Finalized TSVs for all gathered data types. These are ready for ingestion
    into INS

- reports/:
    - Summary statistic report csvs with high-levelgrant data
    - Report of publications removed from publication.csv with reasons
    - Data validation Excel for QA testing
"""


import config
from modules.gather_program_data import gather_program_data
from modules.gather_grant_data import gather_grant_data
from modules.gather_project_data import gather_project_data
from modules.build_program_project_stats import build_program_project_stats
from modules.gather_publication_data import gather_publication_data
from modules.gather_geo_data import gather_geo_data
from modules.gather_sra_data import gather_sra_data
from modules.package_output_data import package_output_data
from modules.build_validation_file import build_validation_file


def main():
    """Main function for the INS Data Gathering pipeline."""

    # STEP 1: PROGRAMS
    # Gather program data. Load, clean, and validate from curated file.
    programs_df = gather_program_data(config.QUALTRICS_CSV_PATH)

    # STEP 2: GRANTS
    # Gather, format, and save grants data for each program
    grants_df = gather_grant_data(programs_df, print_meta=False)

    # STEP 3: STATS
    # Build and save reports describing the programs and grants data
    build_program_project_stats(grants_df)

    # STEP 4: PROJECTS
    # Aggregate, format, and save project data from grants data
    projects_df = gather_project_data(grants_df)

    # STEP 5: PUBLICATIONS
    # Gather, process, and save publication data
    publications_df = gather_publication_data(projects_df, print_meta=False)

    # STEP 6: GEO DATASETS
    # Gather, process, and save GEO dataset data
    gather_geo_data(publications_df, overwrite_intermeds=False)

    # STEP 7: SRA DATASETS
    # Gather, process, and save SRA dataset data
    gather_sra_data(publications_df, overwrite_intermeds=False)

    # OPTIONAL STEP: CEDCD DATASETS
    # Process and save CEDCD cohort data
    # If needed, update/run/curate `modules/gather_cedcd_data.py` independently

    # OPTIONAL STEP: VIVLI DATASETS
    # Process and save a Vivli search results CSV
    # If needed, update/run/curate `modules/gather_vivli_data.py` independently

    # OPTIONAL STEP: DRYAD DATASETS
    # Gather, process, and save Dryad dataset data
    # If needed, update/run/curate `modules/gather_dryad_data.py` independently

    # OPTIONAL STEP: ZENODO DATASETS
    # Gather, process, and save Zenodo dataset data
    # If needed, update/run/curate `modules/gather_zenodo_data.py` independently

    # OPTIONAL STEP: HARVARD DATAVERSE DATASETS
    # Gather, process, and save Harvard Dataverse dataset data
    # If needed, update/run/curate `modules/gather_dataverse_data.py` independently

    # OPTIONAL STEP: CTD^2 DATASETS AND FILES
    # Process, map, and save CTD^2 datasets and files. Unlikely to change often.
    # Run only when needed to reassign UUIDs and/or remap files to datasets

    # OPTIONAL STEP: DBGAP DATASETS
    # If needed, update/run/curate `modules/gather_dbgap_data.py` independently

    # OPTIONAL STEP: TCIA DATASETS
    # Refresh the TCIA catalog independently with python -m modules.gather_tcia_data.

    # STEP 8: PACKAGE
    # Final packaging steps to store output files as TSVs
    package_output_data()

    # OPTIONAL STEP: IOTN CATALOG TAGS
    # Run modules.apply_iotn_catalog_tags after packaging to gather missing IOTN studies.
    # Later packaging preserves enrichment using the saved IOTN-only overlay.

    # STEP 9: VALIDATE
    # Create report for QA testing of data within site UI
    build_validation_file()

    # OPTIONAL STEP: RESOURCES
    # Curate and validate resources as needed with package_resources()


if __name__ == "__main__":
    main()
