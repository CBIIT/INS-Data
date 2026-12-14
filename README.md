# INS-Data Repository

**Welcome to the Data Gathering Repository for the [Index of NCI Studies (INS)](https://studycatalog.cancer.gov/)!**

This repository uses a curated list of National Cancer Institute (NCI) programs to automate the gathering of information about grants, projects and their associated research outputs. This process uses publicly available resources from the [NIH RePORTER API](https://api.reporter.nih.gov/), [NIH iCite](https://icite.od.nih.gov/api), [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25497/) (through [BioPython](https://biopython.org/docs/1.75/api/Bio.Entrez.html)), and [NCBI dbGaP APIs](https://www.ncbi.nlm.nih.gov/gap/) along with curated and submitted data.

The data gathered here are compatible with the [INS Data Model](https://github.com/CBIIT/ins-model).

![INS-Data simple workflow. This diagram shows a simplified flow of data gathering from programs to grants/projects to publications.](images/ins-data-gathering-simple.png)

## Quick Start

### Option 1: Download the data

The finalized output files for each release are available as a `.zip` on the [Latest Release](https://github.com/CBIIT/INS-Data/releases/latest) page. These TSV files are loaded into the INS database and match the information available when browsing the site.

### Option 2: Run the pipeline yourself

```bash
git clone https://github.com/CBIIT/INS-Data.git
cd INS-Data
uv venv .venv
.venv\Scripts\activate  # Windows. On macOS/Linux: source .venv/bin/activate
uv pip install -r requirements.txt
uv pip install -e .
```

Before running, you will need:

- A CSV of NCI programs from ODS ([step 3](#recreating-the-ins-data-gathering-process))
- An [iCite database snapshot](https://nih.figshare.com/collections/iCite_Database_Snapshots_NIH_Open_Citation_Collection_/4586573), ~10GB ([step 4](#recreating-the-ins-data-gathering-process))
- An [NCBI API key](https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/) in a `.env` file ([step 5](#recreating-the-ins-data-gathering-process))

Then run the full pipeline:

```bash
python main.py
```

For detailed setup, prerequisites, and optional steps, see [How to Use this Repository](#how-to-use-this-repository).

## Table of Contents

- [Quick Start](#quick-start)
- [Data Gathering Workflow](#data-gathering-workflow)
- [How to Use this Repository](#how-to-use-this-repository)
- [Testing](#testing)
- [Errors and Warnings](#errors-and-warnings)

## Data Gathering Workflow

The INS Data Gathering workflow consists of the following steps designed to run together in order:

1. [Gather Programs](#gather-programs)
2. [Gather Grants](#gather-grants)
3. [Gather Projects](#gather-projects)
4. [Gather Publications](#gather-publications)
5. [Gather GEO Datasets](#gather-geo-datasets)
6. [Gather SRA Datasets](#gather-sra-datasets)
7. [Package Data](#package-data)
8. [Validate Data](#validate-data)

The workflow is supported by additional, independent steps run as needed:

- [Process CEDCD Cohorts](#gather-cedcd-datasets)
- [Process Vivli Datasets](#gather-vivli-datasets)
- [Gather Dryad Datasets](#gather-dryad-datasets)
- [Gather Harvard Dataverse Datasets](#gather-harvard-dataverse-datasets)
- [Process CTD^2 Datasets](#process-ctd2-datasets)
- [Gather dbGaP Datasets](#gather-dbgap-datasets)
- [Gather TCIA Datasets](#gather-tcia-datasets)
- [Gather Zenodo Datasets](#gather-zenodo-datasets)
- [Merge Curated dbGaP Datasets](#merge-curated-dbgap-datasets)
- [Generate dbGaP Subset Clones](#generate-dbgap-subset-clones)
- [Apply IOTN Catalog Tags](#apply-iotn-catalog-tags)
- [Process Curated Sources (DCEG Cohorts, NIH Figshare, Mendeley Data, NCCR, DCTD)](#process-curated-sources)
- [Curate Resources](#curate-resources)
- [Check URL Health](#check-url-health)

![INS-Data workflow. This diagram shows a detailed visualization of the steps listed below.](images/ins-data-repo-diagram.png)

## Gather Programs

**This step gathers programs curated by the [NCI Office of Data Sharing (ODS)](https://datascience.cancer.gov/about/organization#ods).**

**Programs** represent a coherent assembly of plans, project activities, and supporting resources contained within an administrative framework, the purpose of which is to implement an organization's mission or some specific program-related aspect of that mission.

Within INS, programs are the highest-level node. Programs contain projects.

### Programs Examples

- [The Childhood Cancer Data Initiative (CCDI)](https://www.cancer.gov/research/areas/childhood/childhood-cancer-data-initiative/about)
- [Cancer Target Discovery and Development (CTD^2)](https://www.cancer.gov/ccg/research/functional-genomics/ctd2)

### Program Workflow

All program processing is handled in the `gather_program_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_program_data.py
```

1. **Process Qualtrics Input**
    - Processes the curated CSV of Programs received from the NCI Office of Data Sharing (ODS). This CSV is an export of survey results from the Qualtrics survey tool. Each Program in this export includes a curation of associated Notices of Funding Opportunities (NOFOs) or Awards.
    - NOTE: Though similar terms, 'Award' is used throughout this documentation to refer to the Award values provided within the Qualtrics CSV, while 'Grant' is used to refer to the grants gathered from NIH RePORTER and used in downstream processing.

2. **Validate provided NOFOs and Awards**
    - Compares each NOFO or Award to expected string formatting patterns to check for validity
    - Generates versioned `invalidAwardReport` and `invalidNofoReport` in the `reports` directory if any unexpected patterns are found
    - Prompts user to review and correct any issues. There are two ways to make corrections:
        1. Make manual changes within the raw qualtrics file `qualtrics_output_{version}_raw.csv` and save as `qualtrics_output_{version}_manual_fix.csv`. Change `QUALTRICS_TYPE` to `manual_fix` within `config.py`.
        2. Add `suggested_fix` and optional `comment` column(s) to the `invalidAwardReport` or `invalidNofoReport` csv and save to the `data/reviewed/{version}/` directory with the `_reviewed` suffix. The validation step will automatically check to see if this file exists and make any suggested changes specified within. If any invalid values still remain after this fix, an `invalidAwardReport_corrected.csv` or `invalidNofoReport_corrected.csv` is generated in the `reports` directory.

3. **Validate Program names and generate IDs**
    - Checks for duplicates or unexpected combinations in Program Names and Program Acronyms
        - If duplicates are found, then a manual fix must be made to the qualtrics input file to avoid downstream issues.
        - Save the fixed file as `qualtrics_output_{version}_manual_fix.csv`. Change `QUALTRICS_TYPE` to `manual_fix` within `config.py`.
    - Generates a `program_id` from the Program Acronym

4. **Generate clean Program file**
    - Saves intermediate `program.csv` in versioned `data/01_intermediate/` directory for reference and downstream use
    - The fields expected are defined and can be modified in `config.py`

## Gather Grants

**This step gathers grants from the [NIH RePORTER](https://reporter.nih.gov/). Only grants associated with programs (above) are gathered.**

**Grants** are financial assistance mechanisms providing money, property, or both to an eligible entity to carry out an approved project or activity. A grant is used whenever the NIH Institute or Center anticipates no substantial programmatic involvement with the recipient during performance of the financially assisted activities.

Within INS, a grant is usually an annual support to a multi-year project.

### Grant Examples

- [5U24CA209999-02](https://reporter.nih.gov/project-details/9338199) | Monitoring tumor subclonal heterogeneity over time and space (FY2017)
- [5U24CA209999-03](https://reporter.nih.gov/project-details/9537424) | Monitoring tumor subclonal heterogeneity over time and space (FY2018)
- [5U10CA031946-23](https://reporter.nih.gov/project-details/6749547) | Cancer and Leukemia Group B (FY2004)
- [1P50CA217691-01A1](https://reporter.nih.gov/project-details/9633845) | Emory University Lung Cancer SPORE (FY2019)

### Grant Workflow

All grants processing is handled within the `gather_grant_data.py` module, except for the statistics step handled with the `build_program_project_stats.py` module. They can be run as independent processes with the commands:

```bash
python modules/gather_grant_data.py
python modules/build_program_project_stats.py
```

1. **Get grants data from NIH RePORTER API**
    - This process takes approximately **5-10 minutes** for ~70 programs
    - For each Key Program, this queries the NIH RePORTER API to gather a list of all associated extramural grants along with descriptive data for each grant.
    - The NOFOs (e.g. `RFA-CA-21-038`; `PAR21-346`) and/or Awards (e.g. `1 U24 CA274274-01`; `P50CA221745`; `3U24CA055727-26S1`) provided for each Key Program are used as the query.
    - The following exclusion are also applied within the query:
        - Subprojects are excluded
        - Grants prior to fiscal year 2000 are excluded
        - Grants receiving no funding from NCI are excluded

2. **Process grants data**
    - Reformats the data received from the NIH RePORTER API for use within INS.
        - Removes extraneous fields and rename fields to match the existing INS data model.
        - Flattens nested JSON structures. In particular, the PI, PO, and agency funding fields have this structure.
        - Formats names to standardize capitalization
    - The fields expected are defined and can be modified in `config.py`

3. **Save grants data for each Program**
    - Adds the associated Program ID to each grant
    - Combines grants data from all programs and store as a versioned `grant.csv` within the `data/01_intermediate/` directory.

4. **Generate program and project statistics**
    - Builds reports useful for testing and validation but not intended for ingestion into the site
        - `grantsStatsByProgram.csv` groups grants data by Key Program and aggregates counts of grants, projects, searched values, and earliest fiscal year
        - `sharedProjectsByProgramPair.csv` lists pairs of Key Programs and counts of projects that are associated with both
    - Statistics are handled within the `build_program_project_stats.py` module

## Gather Projects

**This step derives projects from the grants data gathered from [NIH RePORTER](https://reporter.nih.gov/). All projects are associated with at least one program.**

**Projects** are the primary unit of collaborative research effort, sometimes also known as core projects or parent projects. Projects receive funding from awards to conduct research and produce outputs, often across multiple years.

Within INS, projects are organized as a grouping of grants with identical Activity Code, Institute Code, and Serial Number.

### Project Examples

- [U24CA209999](https://reporter.nih.gov/search/DvzsIDCVf0u9UAR7mykmnA/projects) | Monitoring tumor subclonal heterogeneity over time and space
- [U10CA031946](https://reporter.nih.gov/search/dCmUr6fTQki-RDNTHA81TA/projects) | Cancer and Leukemia Group B

### Project Workflow

All projects processing is handled within the `gather_project_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_project_data.py
```

1. **Aggregate grants into projects**
    - Using the intermediate grants file `grant.csv` as input, this process builds a table of all projects and fills it with information pulled from grants for each project.
    - Each project field is populated using the appropriate aggregation type:

        - **Newest/Oldest**: Some fields should be populated with values from either the newest (e.g. project title, abstract) or oldest (e.g. project start date) grant.
        - **Identical**: Some fields are identical across all grants within a project (e.g. organization and location details). For consistency, the project value is populated with the value from the newest non-supplement grant.
        - **List**: Some fields are populated by gathering and listing all values from all grants within a project (e.g. opportunity number)

    - Newest/oldest grants are decided using the award notice date if available. If not available, fiscal year is used.
    - Because grant supplements are not always representative of the project, supplements are ignored when pulling newest/oldest values when non-supplement grants are available within a project.

2. **Validate values and add Program IDs**
    - Validates that all values that should be identical between grants within a project are identical. Any mismatches are reported in `mismatchedProjectValueReport.csv` in the `reports` directory.
    - Adds Program IDs to projects. To support the data model, any project associated with more than one program will appear multiple times (once for each program).
    - Stores project data in the versioned `project.csv` within the `data/01_intermediate/` directory.

## Gather Publications

**This step gathers publication data from [NIH RePORTER](https://reporter.nih.gov/), [NCBI PubMed](https://pubmed.ncbi.nlm.nih.gov/), and [NIH iCite](https://icite.od.nih.gov/). All publications are associated with at least one project.**

**Publications** gathered for INS only include articles represented in PubMed with a unique PubMed ID. Projects associated with the CCDI program are excluded from the publications workflow.

### Publication Workflow

All publication processing is handled within the `gather_publication_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_publication_data.py
```

1. **Get associated PMIDs from the NIH RePORTER API**
    - This process takes approximately **45 minutes** for ~2500 project IDs
    - For each project in `project.csv`, this queries the NIH RePORTER API to gather a list of all associated PubMed IDs (PMIDs)
        - For information on how NIH RePORTER links projects to publications, [see their FAQ](https://report.nih.gov/faqs#:~:text=How%20are%20projects%20linked%20to%20Publications%3F)
    - Note that the project-to-publication link is many-to-many. A single project can be associated with multiple publications, and a single publication can be associated with multiple projects
    - These are stored in the intermediate "checkpoint" file `projectPMIDs.csv`. For subsequent data gathering runs on the same start date (version), this file can be used instead of gathering PMIDs again.

2. **Gather select PubMed information for each PMID**
    - NOTE: This process can take **several hours** to gather information and is highly dependent upon the number of PMIDs gathered. The rate is approximately 15,000-20,000 publications per hour and it is recommended to run this outside of peak hours (9am - 5pm EST)
    - Uses the [BioPython Entrez](https://biopython.org/docs/1.75/api/Bio.Entrez.html) package to access the PubMed API via Entrez e-Utilities and query PMIDs for PubMed information.
    - The following fields are pulled from PubMed:
        - Title
        - Authors
        - Publication date
            - NOTE: Publication dates are inconsistent within the PubMed data. When month and/or date cannot be identified, they will default to January and/or 1st. (e.g. `2010 Dec` would be interpreted as `2010-12-01` and `2010` as `2010-01-01`). Publication year is never estimated.
    - Because of the long processing time, checkpoint files are saved periodically in a temporary `temp_pubmed_chunkfiles` directory within the versioned `data/01_intermediate/` directory.
        - The default length of each checkpoint file is 2000 rows, but this can be changed in config.py with `PUB_DATA_CHUNK_SIZE`
        - Whenever this workflow is run for the same start date (version), any existing checkpoint files are all loaded together and the unique PMIDs within are accounted for. Each run will check for any missing PMIDs and restart the data gathering wherever it left off. This allows the publications workflow to be stopped and restarted without problems.

3. **Gather iCite information for each PMID**
    - Uses the most recent [NIH iCite bulk download](https://nih.figshare.com/collections/iCite_Database_Snapshots_NIH_Open_Citation_Collection_/4586573) (zipped CSV) to access iCite data for each PMID
    - This manual download process must be completed **before starting the automated workflow**
        - The downloaded `icite_metadata.zip` should be stored in a versioned (e.g. `2023-11/`) directory in the `data/00_input/icite/` directory
            - Note: iCite files are ~10GB and are not stored under git control
        - The download takes **2-4 hours** depending upon download speed.
        - Note: The iCite API was explored, but operates much slower (3-4x) than the PubMed API.
    - The following fields are pulled from iCite:
        - Title
        - Authors
        - Publication Year
        - Citation Count
        - Relative Citation Ratio (RCR)
    - Saves checkpoint file `icitePMIDData.csv` containing all iCite data fields for PMIDs of interest

4. **Combine and clean PubMed and iCite data for each PMID**
    - Adds the unique metrics from iCite (Citation Count & RCR) to the PubMed data for each PMID
    - Checks for any missing values in the PubMed information and fill in with iCite information where available
        - When values are conflicting, PubMed is used as the default. iCite values are only used when PubMed value is completely missing
    - Saves checkpoint file `mergedPMIDData.csv` containing all merged PubMed and iCite data for PMIDs of interest
    - Cleans the publications data by removing rows with the following issues:
        - Publication year before 2000
        - No publication information for any fields from PubMed or iCite
    - Stores a report of removed publications in a versioned `removedPublicationsReport.csv` within the `reports/` directory
    - Stores the intermediate publication output `publication.csv` in the versioned `data/01_intermediate/` directory

## Gather GEO Datasets

**This step gathers Gene Expression Omnibus (GEO) Dataset data from [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) using NCBI E-utilities. All GEO datasets are associated with at least one publication and at least one project.**

### GEO Dataset Workflow

All GEO dataset processing is handled within the `gather_geo_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_geo_data.py
```

1. **Map PMIDs to GEO IDs**
    - Reads the publication data (with PMIDs and project info) and uses NCBI E-utilities to find all GEO dataset IDs (GSE/GDS) linked to each PMID.
    - Saves a mapping of PMIDs to GEO IDs as a checkpoint file for reuse.

2. **Gather GEO Metadata**
    - For each unique GEO ID, retrieves metadata from NCBI using the ESummary API, including accession, title, description, sample count, assay method, and FTP links.
    - Saves the raw metadata as a JSON checkpoint file.

3. **Extract FTP Metadata**
    - For each GEO dataset, connects to the NCBI GEO FTP server and parses the series matrix files to extract additional metadata fields, such as contributors.
    - Saves the extracted FTP metadata as a JSON checkpoint file.

4. **Combine and Format Data**
    - Merges GEO metadata, FTP metadata, and project/program information into a single DataFrame.
    - Adds standardized columns (e.g., URLs, UUIDs, type, repository, and empty fields for downstream compatibility).
    - Removes non-dataset accessions and ensures only GSE/GDS datasets are included.

5. **Save Final Output**
    - Saves the processed `geo_datasets.csv` file in the intermediate data directory for downstream use and validation.

## Gather SRA Datasets

**This step gathers Sequence Read Archive (SRA) dataset data from [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) using NCBI E-utilities. All SRA datasets are associated with at least one publication and at least one project.**

### SRA Dataset Workflow

All SRA dataset processing is handled within the `gather_sra_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_sra_data.py
```

1. **Map PMIDs to SRA IDs**
    - Reads the publication data (with PMIDs and project info) and uses NCBI E-utilities to find all SRA experiment IDs (accessions) linked to each PMID.
    - Processes PMIDs in configurable batches (default 2000) to enable resumption and handle large datasets efficiently.
    - Saves batch mapping files and tracks failed PMIDs for retry in a second pass.

2. **Map SRA IDs to Study IDs**
    - For each unique SRA experiment ID, retrieves the parent study ID (SRP/ERP) using NCBI E-utilities.
    - Handles both NCBI SRA (SRP) and European Nucleotide Archive (ERP) study accessions.
    - Creates a study-centric view by aggregating all PMIDs associated with each unique study.

3. **Gather SRA Study Metadata**
    - For each unique study ID, pulls metadata from NCBI E-utilities.
    - Parses and formats metadata fields like study title, abstract, and investigator.

4. **Link to NCI Programs**
    - Traces INS associations backwards from SRA -> PMID -> Project -> Program
    - Derives associated NCI Division/Office/Center (DOC) and program(s) for each dataset.
    - Combines PMID information from both the SRA metadata and the publication-based mapping.

5. **Generate UUIDs and Format Output**
    - Adds standardized columns like UUIDs, URLs, type, repository name for downstream handling.
    - Applies validation to remove records missing required fields.

6. **Save Final Output**
    - Saves the processed `sra_datasets.csv` file in the intermediate data directory for downstream use and validation.
    - Generates comprehensive reports of failed PMID lookups with error details for troubleshooting.

## Gather CEDCD Datasets

**This step processes cohort metadata from the [NCI Cancer Epidemiology Descriptive Cohort Database (CEDCD)](https://cedcd.nci.nih.gov/). These cohorts are included as datasets in INS and are not enriched by APIs or other external resources.**

### CEDCD Dataset Workflow

All CEDCD cohort processing is handled within the `gather_cedcd_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_cedcd_data
```

1. **Load CEDCD cohort metadata**
    - Reads the input CSV file of cohort metadata received from the CEDCD team.
    - Loads all cohort entries, including multiple versions of the same cohort if present.

2. **Filter to newest cohort versions**
    - Keeps only the newest version of each unique cohort title, ensuring that only the most up-to-date information is included.

3. **Clean and standardize data**
    - Removes newline and hidden return characters from all string fields.
    - Cleans up PI values and standardizes column names and values for INS compatibility.

4. **Add INS-specific fields**
    - Adds required columns such as URLs, UUIDs, type, repository, and empty fields for downstream compatibility.
    - Sets hard-coded values for fields like `primary_disease` and `dataset_doc` as needed.

5. **Save intermediate output**
    - Saves the processed cohort data as `cedcd_datasets.csv` in the intermediate data directory for downstream use and final packaging.

## Gather Vivli Datasets

**This step processes a CSV of clinical studies downloaded from the [Vivli](https://search.vivli.org/) search page. Studies are included as datasets in INS and are not enriched by APIs or other external resources.**

The input CSV is downloaded from the Vivli search UI with the Sponsor Type filter `NIH` and the search `Cancer OR Oncology`. Save it as `data/00_input/vivli/vivli_raw_datasets_{YYYYMMDD}.csv` and set `VIVLI_VERSION` in `config.py` to the same date as `YYYY-MM-DD`. Review the results before processing, because the search also matches non-cancer studies that mention cancer. For the 2026-12-10 download, 5 of 20 studies were removed from the raw CSV by hand: NCT00288626, NCT00104299, NCT00320606, NCT00135694, and NCT00006164.

```bash
python -m modules.gather_vivli_data
python -m modules.package_output_data
```

The gather writes `vivli_datasets.csv` to `data/01_intermediate/vivli/{version}/`, and packaging writes `vivli_datasets.tsv` to `data/02_output/vivli/{version}/`.

| INS field(s) | Vivli mapping |
|---|---|
| `dataset_source_repo`, `dataset_source_id`, `dataset_source_url` | `Vivli`; `NCTID` (e.g. `NCT00002968`); `VivliURL` study page. |
| `dataset_uuid` | UUID5 in the shared INS namespace, named `Vivli\|\|<NCT ID>`. |
| `dataset_title`, `description` | `Title`; `Brief Summary`. |
| `funding_source`, `limitations_for_reuse`, `release_date` | `Lead Sponsor Agency`; `Data Accessibility` plus `Additional Information` (including sharing restrictions); `Study Posted Date` as `YYYY-MM-DD`. |
| `study_type`, `participant_count` | `Clinical Trial` when a `Phase` is listed, otherwise blank; `Number Enrolled`, blank when 0. |
| `study_links` | `Primary DOI`, `Primary Registry URL` (ClinicalTrials.gov), and `Other Resources for Study`. |
| `related_diseases`, `related_terms` | `Condition or Disease`; `Intervention/Treatment`. Vivli separates items with bare commas, so only commas without a following space split items (e.g. `Anemia, Aplastic` stays whole). |
| `dataset_minimum_age_at_baseline`, `dataset_maximum_age_at_baseline` | Bounds of `Ages Eligible For Study` (e.g. `18 Years and older` sets only the minimum). |

`primary_disease` is `Not Reported`; `PI_name`, `GPA`, `dataset_doc`, `dataset_pmid`, `assay_method`, `sample_count`, and `related_genes` are left blank.

## Gather Dryad Datasets

**This step gathers dataset metadata from [Dryad](https://datadryad.org/), a repository for research data, using the [Dryad API](https://datadryad.org/api/v2/docs/). It takes no input files. The search is fixed in `config.py` to datasets affiliated with the National Institutes of Health (ROR `https://ror.org/01cwqze88`) that match the search term `Cancer`.**

### Dryad Dataset Workflow

All Dryad dataset processing is handled within the `gather_dryad_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_dryad_data
```

1. **Search the Dryad API**
    - Pages through the [search endpoint](https://datadryad.org/api/v2/search?org=https%3A%2F%2Fror.org%2F01cwqze88&q=Cancer) (`DRYAD_ORG_ROR` and `DRYAD_SEARCH_TERM` in `config.py`), retrying on rate limiting and server errors.
    - Saves the raw API results as `dryad_search_results.json` in the versioned intermediate directory (`data/01_intermediate/dryad/{DRYAD_VERSION}/`). Existing results are reused unless `overwrite_intermeds=True`, so update `DRYAD_VERSION` in `config.py` to gather a fresh copy.

2. **Map primary article DOIs to PMIDs**
    - Dryad does not provide PMIDs. The DOI of each related `primary_article` is searched in PubMed with NCBI E-utilities, and a PMID is kept only when the DOI matches exactly one PubMed record.
    - Saves the lookups as `dryad_pmid_mapping.csv` so later runs search only new DOIs. Using an NCBI API key in `.env` speeds this up (see [How to Use this Repository](#how-to-use-this-repository)).

3. **Link to NCI funding and DOCs**
    - Extracts NCI core project IDs from the free-text funder award numbers (e.g. `5R01CA237037-05` becomes `R01CA237037`) and uses them as `funding_source`. Awards with CA institute codes are kept whichever funder was entered; awards that cannot be parsed are left in the `funders_raw` column of the intermediate file.
    - Links core projects to INS projects, programs, and NCI Divisions, Offices, and Centers (DOCs) to fill `dataset_doc` when the project and program intermediates exist. Datasets without a match stay blank, since many awards are not in the INS projects.
    - All search results are kept by default. Set `DRYAD_NCI_FUNDED_ONLY = True` in `config.py` to keep only datasets with an NCI funder or CA award number.

4. **Map to the INS dataset data model**
    - Adds standardized columns like UUIDs (deterministic UUID5 of the DOI), URLs, type, and repository name.
    - Maps Dryad fields: `title` to `dataset_title`, `abstract` to `description`, all authors to `PI_name`, `publicationDate` to `release_date`, keywords to `related_terms`, and related works to `study_links`. Dryad does not provide fields like `study_type`, `participant_count`, `assay_method`, or `limitations_for_reuse`, so these are left blank. `primary_disease` is set to `Not Reported`.

5. **Save intermediate output**
    - Saves the processed data as `dryad_datasets.csv` in the intermediate data directory. Extra troubleshooting columns (e.g. `funders_raw`, `nci_funded`) are removed during packaging.
    - Final packaging writes `dryad_datasets.tsv` to `data/02_output/dryad/{DRYAD_VERSION}/`.

## Gather Harvard Dataverse Datasets

This optional workflow gathers published dataset metadata from the
[Harvard Dataverse](https://dataverse.harvard.edu/) API. No input file is used - the default [API search](https://dataverse.harvard.edu/api/v1/search?q=%22National%20Cancer%20Institute%22&type=dataset&subtree=harvard&fq=metadataSource:%22Harvard%20Dataverse%22&sort=score&order=desc)
matches the exact phrase `"National Cancer Institute"` in the Harvard collection and its
children, filtered by datasets and by the `Harvard Dataverse` metadata source. Records Harvard
harvests from other repositories (e.g. ICPSR, Odum, Borealis) are excluded because their
Harvard Dataverse pages redirect to the source repository.

```bash
python modules/gather_dataverse_data.py
python modules/package_output_data.py
```

Set `DATAVERSE_SEARCH_PARAMS` and the snapshot date `DATAVERSE_VERSION` in `config.py`.
Use a **new version** to refresh the APIs or change the search. The gatherer pages through
the [Search API](https://guides.dataverse.org/en/latest/api/search.html), then requests the
latest published version from the [Native API](https://guides.dataverse.org/en/latest/api/native-api.html)
by numeric entity ID, without requesting file metadata. It checks the persistent ID and
version against the search hit. Incomplete pages, repeated entity IDs or DOIs, non-DOI
persistent IDs, or a version that changed mid-gather stop the run rather than produce a
partial CSV.

Under `data/01_intermediate/dataverse/<version>/`, `dataverse_search_results.json` and
`published_versions/` cache the search and individual detail responses locally (git-ignored).
A rerun resumes missing detail requests; completed snapshots need no Dataverse calls.
The gatherer is independent of the other dataset gatherers and prints progress for
searching, published metadata validation, formatting, PubMed/DOC enrichment, and saving.
`dataverse_pmid_mapping.csv` saves article DOI lookups (`doi`, `pmid`, `pubmed_matches`) so later
runs search only new DOIs. A PMID is kept only when the DOI matches one PubMed record that lists
the same DOI. Failed searches and missing or unusable PubMed summaries are not saved as misses;
those DOIs are searched again on the next run.
The gather produces `dataverse_datasets.csv`; normal packaging writes the INS TSV to
`data/02_output/dataverse/<version>/dataverse_datasets.tsv`. Intermediate-only columns
identify the source collection, selected entity/version, article DOIs submitted for lookup,
and mapped programs.

| INS field(s) | Dataverse mapping |
|---|---|
| `dataset_source_repo`, `dataset_source_id`, `dataset_source_url` | `Dataverse`; bare DOI as published (e.g. `10.7910/DVN/OZPNEA`); the Harvard Dataverse landing page opened by persistent ID (e.g. `https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/OZPNEA`). |
| `dataset_uuid` | UUID5 in the shared INS namespace, named `Dataverse\|\|doi:<DOI>`. DOIs are lowercased for identity only. |
| `dataset_title`, `description`, `PI_name` | Citation title, sanitized rich-text descriptions, and author names as supplied, including organizations. Search metadata is a fallback. Missing descriptions get a Dataverse-specific placeholder. |
| `release_date` | Complete publication date or, failing that, a complete source distribution date, formatted `MM/DD/YYYY`. Production, deposit, and release timestamps are not substituted. |
| `limitations_for_reuse` | Reported license, terms of use/access, restrictions, conditions, and citation requirements. Missing terms are not evidence of open access. |
| `dataset_pmid`, `study_links` | Related publication identifiers, PubMed links, and explicitly labeled PMIDs; article DOIs without direct PMIDs are resolved through PubMed only on a single result with a matching DOI. The dataset DOI is not searched. Links start with the dataset's own `https://doi.org/` link, then publication links, then URLs from related materials, related datasets, alternative URLs, and data sources. |
| `funding_source`, `dataset_doc` | NCI core projects from structured grant numbers, using the Zenodo award rules. Local INS project/program intermediates supply DOCs when available; unmatched DOCs stay blank. |
| `related_terms`, `study_type`, `assay_method` | Subjects, keywords, topics, kinds of data, and CAFE dataset terms; explicit biomedical study design or social-science time method; reported assay technologies and measurements. |

`primary_disease` is `Not Reported`; `GPA`, gene/disease lists, and participant/sample
counts are left blank rather than inferred. In particular, a file count or target sample
size is not an observed sample count.

## Gather TCIA Datasets

TCIA is a standalone, dataset-level source, independent of Qualtrics. Each visible
[Dataset Explorer](https://www.cancerimagingarchive.net/dataset-explorer/) Collection
or Analysis Result is one INS `dataset` with `dataset_source_repo = TCIA`. No image,
file-level, or participant records are downloaded. The 2026-12-03 snapshot contains
239 Collections and 54 Analysis Results; future releases use the totals the API
reports rather than a hard-coded count.

From the repository root, with the project requirements installed:

```bash
python -m modules.gather_tcia_data
python -m modules.package_output_data
```

The gatherer reads [TCIA's WordPress API](https://cancerimagingarchive.net/api/v2/collections/?page=1&per_page=1&v=1)
(`collections/` and `analysis-results/`, `v=1` for full text), enriches each DOI
from [DataCite](https://api.datacite.org/), and looks up PMIDs for cited
publications with [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/).
None requires a key; `NCBI_EMAIL` and `NCBI_API_KEY` from `.env` are used if set,
which raises NCBI's rate limit from 3 to 10 requests per second.

Set `TCIA_VERSION` in `config.py` to a **new snapshot date** to refresh the APIs.
The source records, the DataCite fields used and the PubMed lookups
(`tcia_pubmed.json`) are cached in `data/01_intermediate/tcia/<version>/`; a rerun
with complete caches works offline.
Incomplete catalogs, missing/duplicate DOIs (including case variants), failed
requests, a TCIA data type not listed in `ASSAY_METHODS` or `NON_ASSAY_TYPES`, or a
primary disease not listed in `DISEASE_GROUPS` for a DOI without an override
(in `modules/gather_tcia_data.py`) stop the gather rather than publish a partial
CSV. Classify a new data type or disease in one of those lists and rerun. For an HTTP failure see
`reports/tcia/<version>/api_errors.csv` rerun to retry
missing DataCite and PubMed lookups.
The intermediate `tcia_datasets.csv` is picked up by the normal packaging step,
which also processes other sources with intermediates. The load file is
`data/02_output/tcia/<version>/tcia_datasets.tsv`.

| INS field(s) | TCIA mapping |
|---|---|
| `dataset_source_id`, `dataset_uuid` | DOI as published; dbGaP's deterministic UUID5 namespace with name `TCIA\|\|<lowercase DOI>`, so a change in DOI letter case keeps the UUID. |
| `study_type`, `dataset_source_url`, `study_links` | `Imaging Collection` or `Imaging Analysis Result`; TCIA landing page; DOI resolver link, respectively. |
| `dataset_title`, `description` | Full title and formatted summary (abstract if summary is empty). Keep text, lists, tables and links; resolve relative links against TCIA. |
| `PI_name`, `release_date` | All DataCite creators in citation order (duplicates removed) and DOI registration date (`YYYY-MM-DD`). |
| `primary_disease` | A DOI listed in `PRIMARY_DISEASE_OVERRIDES` gets its assigned INS category regardless of the TCIA disease labels (e.g. `10.7937/rrse-w278` and `10.7937/3yat-e768` → `Brain Cancer`). Add overrides as lowercase DOI → INS category; lookup is case-insensitive. For other DOIs, use the one reported disease, or `Multiple Cancer Types` if several. `Non-Cancer`, `Metastatic disease`, `Various` and `Not Applicable` are not counted; if only those are reported, use the first other than `Not Applicable`, or `Not Reported` if none. `DISEASE_GROUPS` then maps the result to an INS category (e.g. `Glioblastoma` → `Gliomas`, `Various` → `Multiple Cancer Types`). |
| `related_diseases` | Original TCIA `cancer_types` names, separated by semicolons. A DOI override never changes this field. |
| `assay_method` | Union of top-level and per-download data types that describe acquisition, with readable names (e.g. `MR` → `Magnetic Resonance Imaging (MRI)`, `Whole Slide Image` → `Whole Slide Imaging`; see `ASSAY_METHODS`). Clinical, documentation, annotation and derived types (e.g. `Demographic`, `Other`, `RTSTRUCT`, `Segmentation`, `Measurement`) are omitted, so some Analysis Results have none. |
| `limitations_for_reuse` | Distinct sorted download license labels. |
| `dataset_pmid` | PMIDs of TCIA "Publication Citation" entries: direct PubMed links, plus each cited DOI's PMID when PubMed returns exactly one article whose record lists that DOI. |
| `related_terms` | Explicit TCIA species, cancer locations and program name, deduplicated, excluding placeholder values in `NON_RELATED_TERMS` (`Not Applicable`, `Various`, `Community`); `Not Reported` if none. |
| `participant_count`, `funding_source` | TCIA subjects; award numbers from the funding table and recognizable grant IDs in acknowledgements. NIH awards are reduced to the core project number (e.g. `2P50CA098131-17`, `P50 CA98131` → `P50CA098131`) and deduplicated; other IDs are kept as written. |

`GPA`, `dataset_doc`, `related_genes` and `sample_count` are left
blank. To review a load, filter **Datasets & Cohorts → Data Resource → TCIA** in
INS, compare the count to the snapshot, and spot-check a Collection and an Analysis
Result on both the preview card and detail page.

## Gather Zenodo Datasets

**This step gathers dataset metadata from [Zenodo](https://zenodo.org/), a general-purpose research repository, using the [Zenodo Records API](https://developers.zenodo.org/#records). It takes no input files. The search is set in `config.py` to records of resource type Dataset that match the exact phrase `"National Cancer Institute"`**

### Zenodo Dataset Workflow

All Zenodo dataset processing is handled within the `gather_zenodo_data.py` module and can be run as an independent process, followed by packaging, with the commands:

```bash
python -m modules.gather_zenodo_data
python -m modules.package_output_data
```

1. **Search the Zenodo API**
    - Pages through `https://zenodo.org/api/records` (`ZENODO_SEARCH_QUERY`, `ZENODO_RESOURCE_TYPE`, and `ZENODO_SORT` in `config.py`). Only the latest version of each record is returned.
    - Records are requested in Zenodo's native InvenioRDM JSON format (`Accept: application/vnd.inveniordm.v1+json`). Unlike the documented legacy format, it includes structured creator names, ROR IDs for affiliations and funders, license titles, and award numbers.
    - No key is required. Anonymous requests are limited to 25 records per page; an optional `ZENODO_API_TOKEN` in `.env` raises this to 100 (see [How to Use this Repository](#how-to-use-this-repository)). Requests are retried on connection errors, rate limiting (HTTP 429), and server errors, and pause when Zenodo's rate limit is used up.
    - Saves the raw API results as `zenodo_search_results.json` in the versioned intermediate directory (`data/01_intermediate/zenodo/{ZENODO_VERSION}/`). Existing results are reused unless `overwrite_intermeds=True`, so update `ZENODO_VERSION` in `config.py` to gather a fresh copy. Due to large filesize, `zenodo_search_results.json` is included in `.gitignore`

2. **Exclude unusable metadata**
    - Drops records whose title has no visible text (including whitespace-only or empty HTML). Titles such as `test` are not automatically excluded; exclude individual test deposits by record ID in `CUSTOM_EXCLUSIONS`.
    - Records without a description are kept and get the placeholder `No description provided within dataset source: Zenodo`.
    - Uses the small, offline `langdetect` library on the actual title and description, not Zenodo's sometimes inaccurate language labels. Detection is deterministic. URLs and email addresses are ignored; text with fewer than 50 letters is considered uncertain.
    - Drops records when the combined non-English language score is at least 0.9, unless either field shows evidence of English (score at least 0.1). Short, uncertain and mixed-language metadata is retained conservatively. This is a screening heuristic, not a guarantee of language or scientific relevance.
    - Saves excluded record IDs, titles and reasons to `zenodo_excluded_records.csv`. The raw JSON is unchanged, so filters are reapplied even when a cached snapshot is reused.
    - To exclude specific records after review, add their Zenodo record IDs and optional reasons to `CUSTOM_EXCLUSIONS` in `config.py`, e.g. `'13785527': 'empty_test_dataset'`. A blank reason is recorded as `custom_exclusion`. Built-in checks run first, so a record already excluded keeps its built-in reason. IDs not found in the search results, or already excluded, are noted in the console and otherwise ignored.

3. **Map related publications to PMIDs**
    - Uses related identifiers with a publication relation (`IsSupplementTo`, `IsPublishedIn`, `IsDescribedBy`, `IsDocumentedBy`, `IsCitedBy`, `IsReferencedBy`), unless Zenodo types them as a non-publication such as a dataset. PubMed IDs and PubMed links are used directly.
    - Publication DOIs are searched in PubMed with NCBI E-utilities, and a PMID is kept only when the DOI matches exactly one PubMed record. A record DOI registered outside Zenodo and Dryad is also searched, since depositors sometimes reuse the article DOI.
    - Saves the lookups as `zenodo_pmid_mapping.csv` so later runs search only new DOIs.

4. **Link to NCI funding and DOCs**
    - Extracts NCI core project IDs from the award numbers of structured Zenodo funding entries (e.g. `5R01CA237037-05` becomes `R01CA237037`) and uses them as `funding_source`. The rules match Dryad: awards with CA institute codes are kept whichever funder was entered, and intramural `ZI*` awards are kept only when the funder is NCI. Grant numbers mentioned only in descriptions are not used. The original funders and awards are kept in the `funders_raw` column of the intermediate file.
    - Links core projects to INS projects, programs, and DOCs to fill `dataset_doc` when the project and program intermediates exist.

5. **Flag NCI-related datasets**
    - The phrase search also matches records that only mention NCI and records from non-US institutes with the same name (e.g. in Italy, Egypt, or Thailand). All records passing the quality checks are kept by default.
    - The intermediate file flags `nci_funded` (an NCI funder, matched by ROR `040gcmg81` or name, or an NCI core project) and `nci_affiliated` (a creator affiliated with NCI, matched by ROR or name). Name matches exclude non-US institutes listed in `NON_US_NCI_PATTERN` in `gather_zenodo_data.py`.
    - Set `ZENODO_NCI_RELATED_ONLY = True` in `config.py` to keep only datasets that are NCI-funded or NCI-affiliated.

6. **Map to the INS dataset data model**

    | INS field(s) | Zenodo mapping |
    |---|---|
    | `dataset_source_id`, `dataset_source_url` | Zenodo record ID and record page (`https://zenodo.org/records/{id}`) of the latest version. |
    | `dataset_uuid` | Deterministic UUID5 of `Zenodo\|\|<concept record ID>` in the namespace shared with other INS datasets. All versions of a record share the concept ID, so the UUID does not change when a new version is published. |
    | `dataset_title`, `description` | Title and description; records missing a title are excluded, and missing descriptions get the placeholder from step 2. The description keeps text, lists, tables, and links (relative links resolve against Zenodo). Non-ASCII characters and apostrophes are stored as HTML codes so they survive packaging. |
    | `PI_name` | All creators in order as `First Last`; organizations as written. |
    | `release_date` | Publication date formatted as `MM/DD/YYYY`. Incomplete year-only or year/month dates are left blank rather than guessing the missing day. Invalid dates raise an error instead of being silently replaced. |
    | `limitations_for_reuse` | For records that are not open, an access note first (`Restricted file access` or `Embargoed file access until {date}`), then license titles. Restricted and embargoed records are kept. |
    | `study_links` | The Dryad landing page first, when applicable, then the record DOI and concept DOI supplied by Zenodo. Includes related publication/other links and alternate identifier DOIs. DOI links use `https://doi.org/` and are deduplicated case-insensitively. External DOIs are preserved; no Zenodo DOI is invented. Version-lineage links and identifiers that cannot be linked (e.g. bare GEO accessions) are skipped. |
    | `dataset_pmid`, `funding_source`, `dataset_doc` | See steps 3 and 4. |
    | `related_terms` | Keywords and subjects, deduplicated. |
    | `primary_disease` | `Not Reported`. |

    `GPA`, `assay_method`, `study_type`, `participant_count`, `sample_count`, `related_genes`, and `related_diseases` are left blank.

7. **Save intermediate output**
    - Saves the processed data as `zenodo_datasets.csv` in the intermediate data directory. Extra troubleshooting columns (`program_id`, `record_doi`, `concept_record_id`, `access_status`, `communities`, `publication_dois`, `nci_funded`, `nci_affiliated`, and `funders_raw`) are removed during packaging.
    - Final packaging writes `zenodo_datasets.tsv` to `data/02_output/zenodo/{ZENODO_VERSION}/`.

**Overlap with Dryad:** Zenodo hosts copies of Dryad datasets under their original Dryad DOI (86 in the 2026-12-08 snapshot). These are kept as Zenodo datasets and link to their Dryad landing page. A dataset can also appear in the [Dryad gather](#gather-dryad-datasets) if it matches that search.

## Gather dbGaP Datasets

**This independent step gathers NCI-supported datasets from the [NCBI dbGaP](https://www.ncbi.nlm.nih.gov/gap/). These are not necessarily associated with any of the Programs, Grants, Projects, or Publications gathered in the main workflow.**  

**Datasets** within INS represent open-access or controlled data released as an output of an NCI-supported effort. INS datasets are sourced from dbGaP study metadata as well as several other repositories and curated sources described below.

### dbGaP Dataset Examples

- [phs002790](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs002790) | Childhood Cancer Data Initiative (CCDI): Molecular Characterization Initiative
- [phs002153](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs002153) | Genomic Characterization CS-MATCH-0007 Arm S1

### Dataset Workflow

All Dataset gathering steps are handled within the `gather_dbgap_data.py` module.  
**This module is not included in the `main.py` workflow and must be run independently:**

```bash
python modules/gather_dbgap_data.py
```

NOTE: This module is intended to automate the effort to gather a large number of datasets, but the results must undergo manual review and curation. Because of this, the datasets module is not intended to be run as regularly as the main workflow.

1. **Load input CSV of NCI-supported dbGaP studies**
    - CSV is retrieved from the dbGaP Advanced Search by filtering for IC: NCI and downloading resulting list
    - This list has phs study accessions of interest along with some descriptive metadata

2. **Enrich dataset data with dbGaP API resources**
    - Use the [dbGaP Study Metadata API](https://submit.ncbi.nlm.nih.gov/dbgap/api/v1/docs/) to gather additional study metadata for each phs
    - Use the [dbGaP SSTR API](https://www.ncbi.nlm.nih.gov/gap/sstr/swagger/) to gather additional study metadata for each phs
    - NOTE: An endpoint can return an HTML error or access-challenge page even with HTTP status 200. Gathering stops with the accession, URL, status, and content type rather than treating that response as metadata. If a reCAPTCHA browser-verification challenge is detected, contact NCBI for supported programmatic access. Investigate or retry other non-JSON responses when the API is available. This also applies to additional IOTN dbGaP studies.

3. **Enrich dataset data with NCI administrative information**
    - Use a file received from the NCI Office of Data Sharing (ODS) that monitors dbGaP data submissions as input
    - Associate Grant Program Administrators (GPAs) and NCI Divisions, Offices, and Centers (DOCs) with each phs
    - Lookup tables associating GPAs and DOCs were built using public information from the following resources:
        - [CBIIT GDS Policy Contact Information](https://datascience.cancer.gov/data-sharing/genomic-data-sharing/genomic-data-sharing-policy-contact)
        - [NIH Scientific Data Sharing](https://sharing.nih.gov/genomic-data-sharing-policy/resources/contacts-and-help)

4. **Manually review and curate final datasets file**
    - Combine and clean all dataset inputs and export as a CSV for curation
    - Missing, erroneous, or unstructured source data is refined by expert curation
    - The curated file is validated and ready for INS data loading

## Merge Curated dbGaP Datasets

**This independent step merges a previously curated dbGaP datasets file with a newly gathered dbGaP datasets file.** It preserves hand-curated values from previous releases while incorporating any newly added studies from the latest dbGaP search results.

### Merge Workflow

All merge processing is handled within the `merge_curated_dbgap.py` module and can be run as an independent process with the command:

```bash
python modules/merge_curated_dbgap.py
```

NOTE: This module should be run after `gather_dbgap_data.py` has produced a new gathered output and a curated file from a previous release is available.

1. **Load old curated and new gathered datasets**
    - Loads the previously curated dbGaP TSV (from the prior release cycle) and the newly gathered dbGaP TSV
    - Uses the short `dataset_source_id` (for example, `phs002790`) as the stable study identity
    - Compares `dataset_source_accession` (for example, `phs002790.v7.p1`) to detect a new dbGaP release

2. **Merge datasets**
    - Merge new and old dbGaP TSVs and assign into groups based on accession changes
        - `unchanged`: keeps the previously curated row when the full accession has not changed
        - `updated`: uses the newly gathered row when the full accession has changed
        - `new`: uses the newly gathered row when the short accession is new
        - `old_only`: keeps the previously curated row when the study is absent from the new gathering
    - Uses deterministic UUID5 values based on the short `dataset_source_id` and `dataset_source_repo`, so dbGaP studies retain their UUID across accession versions.

3. **Prepare curator review**
    - Adds the `curation_status`, `previous_source_accession`, and `current_source_accession` review columns
    - Sorts rows as `updated`, `new`, `old_only`, then `unchanged` so studies requiring review appear first

4. **Save merged output**
    - Saves the merged file as `dbgap_datasets_merged.tsv` in the versioned `data/01_intermediate/dbgap/` directory
        - Saved as UTF-8 with a BOM so Excel displays accented letters and symbols correctly
    - The merged file is ready for manual curation before final packaging

## Generate dbGaP Subset Clones

**This independent step creates cloned dataset entries for dbGaP studies that are also available through other NCI data repositories**, such as the [Cancer Research Data Commons (CRDC)](https://datacommons.cancer.gov/) or the [NCI Genomic Data Commons (GDC)](https://gdc.cancer.gov/).

For each dbGaP study tagged with a storage distribution, this step clones the row from the final curated dbGaP output and relabels it with the target repository name. All other field values (including the `dataset_source_id` and `dataset_source_url`, which still point to dbGaP) are preserved unchanged. A new deterministic UUID5 is generated for each clone.

### Subset Clone Workflow

All subset clone processing is handled within the `gather_dbgap_subset_clones.py` module and can be run as an independent process with the command:

```bash
python modules/gather_dbgap_subset_clones.py
```

NOTE: This module should be run **after** `package_output_data.py` has produced the final curated clean dbGaP TSV. It does not modify the source file.

1. **Load subset CSVs**
    - For each configured subset key (e.g. `CRDC`, `CTDC`, `GDC`), loads the corresponding subset CSV from `data/00_input/dbgap/` to get the set of relevant phs accessions
    - Multiple subset keys can map to the same target repository (e.g. both `CRDC` and `CTDC` subsets produce clones labelled "CRDC")

2. **Clone and relabel matching rows**
    - Filters the curated clean dbGaP output to rows matching the subset phs accessions
    - Replaces `dataset_source_repo` with the target repository name
    - Generates a new deterministic UUID5 for each clone based on the target repo and phs accession
    - When the same phs accession appears in multiple subsets that map to the same repo, only one clone is produced

3. **Save subset clones output**
    - Saves the cloned dataset entries as `dbgap_subset_clones.tsv` in the versioned `data/02_output/dbgap/` directory

## Apply IOTN Catalog Tags

**This independent step applies curated IOTN catalog tags to packaged dbGaP, GEO, and SRA datasets.** Studies from the [IOTN Data Sharing Catalog](https://www.iotnmoonshot.org/en/resources/data-sharing-catalog) keep their real source repository. Later packaging preserves the enrichment using a small IOTN-only overlay. Studies without a dbGaP, GEO, or SRA ID are left out.

The catalog rarely changes, so it is curated **by hand** into a small tags file with one row per study. The module applies that file exactly as written and does no parsing or lookups of the original catalog. See [Curating the IOTN Tags File](#curating-the-iotn-tags-file).

### IOTN Catalog Workflow

All IOTN catalog application steps are handled within the `apply_iotn_catalog_tags.py` module and can be run as an independent process from the repository root:

```bash
python modules/apply_iotn_catalog_tags
```

NOTE: Run this module **after** `package_output_data.py` to initialize IOTN or gather newly missing studies. Neither command needs arguments. When revising or removing existing tags, run packaging first; the standalone application is additive.

1. **Load curated tags and packaged datasets**
    - Reads the hand-curated tags CSV and the configured dbGaP/GEO/SRA TSVs, not normal source intermediates
    - Prefers curated clean dbGaP/SRA outputs when present. Ensure these are current, not stale alternate outputs
    - Reports a missing source TSV as `not_packaged`

2. **Gather additional studies**
    - Reuses saved additional metadata and gathers studies absent from both the packaged TSVs and the overlay
    - Fetches GEO/SRA metadata from NCBI using the usual environment credentials. Additional dbGaP studies also need the Advanced Search download listed below
    - Does not refresh already-saved metadata on every run
    - Reports failed gathering and stops before replacing TSVs or the saved overlay
    - If a non-JSON dbGaP API response (including a reCAPTCHA challenge) stops a batch, the failed-attempt CSV lists each unresolved accession in that batch with the upstream error. Accessions absent from the Advanced Search download keep their separate missing-input reason

3. **Apply curated tags**
    - Appends curated program names to `related_terms` as `NCI Program Name: {program}` without repeating existing values. No catalog link is added to `study_links`
    - Replaces `assay_method` with the curated IOTN value when that value is not blank
    - Fills GEO/SRA diseases only when the primary disease is blank or `Not Reported`; leaves dbGaP diseases alone
    - Reports sibling and disease-vocabulary warnings without making automatic corrections

4. **Save outputs and reports**
    - Saves untagged additional metadata and stable UUIDs for reuse during later packaging
    - Backs up changed source TSVs, stages each replacement beside its destination, and swaps it into place only after serialization succeeds; leaves unchanged source TSVs alone
    - Regenerates curated dbGaP subset clones and updates gathered-output checksums
    - Publishes coverage and field changes together. Character QA runs during packaging, not during standalone IOTN tagging

### Preserve IOTN During Packaging

After initialization, packaging alone preserves IOTN enrichment and additional studies without network access:

```bash
python modules/package_output_data
```

The `preserve_iotn_overlay.py` helper runs at each dbGaP/GEO/SRA writer, after normal standardization and before saving the TSV. It reads only the curated tags and saved IOTN-only metadata. Source selection, packaging order, other repositories, and QA/checksum steps are unchanged.

1. **Keep fresh source metadata**
    - Matches by repository plus accession and appends saved studies only when still listed in the tags CSV and absent from the fresh source
    - Retains supplemental UUIDs on normal-source takeover without replacing fresh titles, diseases, or other metadata
    - Requires the configured packaged columns for each source represented in a nonempty overlay. Every published IOTN-involved row must have a nonblank `type` and `dataset_source_url`. A blank curated assay leaves the source assay unchanged

2. **Reapply current tags**
    - Rebuilds enrichment from the tags CSV rather than copying old merged output columns
    - Revising or removing a tags row replaces or removes its earlier contribution on a fresh package
    - Removing a tags row also removes any supplement-only record, but not an independently gathered study. Keep retired overlay rows for their UUIDs

3. **Report checks and updates**
    - Prints an IOTN check for each source, followed by included-study, additional-dataset, and field-update counts, including zero-change results
    - Without a saved overlay, leaves the source unchanged and prints initialization instructions
    - With an overlay, warns about newly missing metadata so the standalone application can gather it after packaging
    - Missing or malformed required files for an active overlay raise an error at the affected source writer, not a pipeline-wide preflight

NOTE: Packaging does not regenerate clones. Run the standalone IOTN application or the existing clone module after a dbGaP refresh.

### IOTN Input and Output Files

Inputs in `data/00_input/iotn/` (versions are set by `IOTN_CATALOG_VERSION` in `config.py`):

- `INS_IOTNCatalog_tags_{version}.csv`: the hand-curated tags file (required)
- `dbgap_additional_studies_{version}.csv`: an [NCBI dbGaP Advanced Search](https://www.ncbi.nlm.nih.gov/gap/advanced_search/) CSV download covering additional dbGaP studies absent from the packaged output and saved overlay
- `INS_IOTNCatalog_curated_{version}.csv`: the original catalog. It is the source of record for curating the tags file and is not read by the code

**Retain `data/01_intermediate/iotn/{version}/iotn_overlay.tsv`.** This file stores additional studies in packaged schema, before adding curated tags or fallback diseases. The tags CSV and this file together form the reusable overlay. No normal-source rows or complete source files are copied into it.

The overlay is a release input, not a disposable output. Keep it with the tags file and copy it forward between releases. Existing metadata can be curated in this TSV when necessary, preserving its schema and UUIDs and saving as UTF-8 tab-delimited text; rerun packaging to apply the correction. Raw dbGaP API results (`dbgap_study_metadata.json` and `dbgap_sstr.json`) are retained under `data/01_intermediate/iotn/{version}/` and reused when present, including after a failed run. These are whole-file caches: remove the relevant JSON to refresh it or gather studies not covered by it. Only the filtered input and fetched CSV use a temporary `.iotn-dbgap-*` folder, removed automatically on completion or error; API error reports and backups are retained.

Deleting packaged TSVs is safe for rebuilding IOTN from normal inputs plus the retained overlay. Deleting the overlay is not: restore it from the release copy. Reinitializing from scratch can change GEO UUIDs. The application will not guess supplemental origins from already-tagged outputs when the overlay is missing.

Each packaged TSV has a small `.iotn/{packaged_filename_stem}_added.csv` in its output directory recording the accessions actually appended to that file. A header alone means none were appended. Keep it with that release; it is not an INS loader TSV. Packaging refreshes it from fresh source data. A standalone rerun uses it so an additional study stays `added` until a normal source supplies it. If this provenance is missing for already-published supplemental rows (including an older release), repackage the affected source from its normal inputs rather than guessing from the overlay or UUID.

The standalone application publishes `iotn_coverage.csv` (`in_ins`, `added`, or `not_packaged`) and `iotn_changes.csv` under `reports/iotn/{version}/` only after the output updates and applicable checksum and clone steps finish. These describe the latest successful application, not every packaging run. An unresolved gathering attempt writes its `unresolved` rows and reasons under `failed_attempts/` instead of replacing the release reports. Sibling and disease-vocabulary checks are warnings, not automatic corrections.

### Curating the IOTN Tags File

Build `INS_IOTNCatalog_tags_{version}.csv` once per catalog version (save as **CSV UTF-8** from Excel). Everything the code would otherwise have to interpret is decided here:

| Column | Required | What to enter |
|---|---|---|
| `dataset_source_repo` | Yes | `dbGaP`, `GEO`, or `SRA` |
| `dataset_source_id` | Yes | One clean, version-less ID per row: `phs001657` (not `phs001657.v2.p1`), `GSE262030`, `SRP496707`. No spaces or multiple IDs |
| `related_terms` | Yes | Plain NCI program names, `;`-separated, no URLs, with `IOTN` last (e.g. `ARTNet;DRSN;IOTN`). Each is appended as `NCI Program Name: {program}` (e.g. `NCI Program Name: ARTNet`). Leave blank when the catalog Network is `Other` or blank |
| `primary_disease` | Yes | GEO/SRA only: the INS `primary_disease` term to use when the record has none. Leave blank for dbGaP |
| `related_diseases` | Yes | GEO/SRA only: any further INS terms, `;`-separated. Applied only together with `primary_disease` |
| `assay_method` | Yes | The catalog Data Type (e.g. `WES; RNA-Seq`). Replaces the dbGaP/GEO/SRA `assay_method`. Leave blank to keep the source value |
| `title`, `notes` | No | For your reference. Ignored by the code |

Rules:

1. **One row per study.** Give each dbGaP, GEO, and SRA ID in a catalog row its own row. A study listed on several catalog rows becomes a single row with the networks combined
2. **Skip catalog rows with no dbGaP, GEO, or SRA ID.** Their absence from the file is how they are left out
3. **Write the INS disease terms directly.** Replace the catalog Cancer Types with existing INS `primary_disease` terms (for example `Breast Carcinoma` becomes `Breast Cancer`). Put the best primary disease first. The application reports terms not used as primary diseases in the packaged inputs
4. **Add both halves of a GEO/SRA pair.** A GEO series and the SRA study that links to it are the same study. List both; the application warns about pairs where only one is listed
5. **Leave dbGaP diseases blank.** dbGaP studies always keep the diseases dbGaP provides

When the catalog is updated, copy and revise the tags file with the new version in its name. Copy `iotn_overlay.tsv` into the new version's IOTN directory to preserve identities, update `IOTN_CATALOG_VERSION` in `config.py`, then package and apply IOTN. When only tag text changes and all required metadata already exists, packaging alone is sufficient. Do not use already-enriched outputs as replacement normal intermediates.

## Process CTD^2 Datasets

**This independent step processes curated datasets and file metadata from the [Cancer Target Discovery and Development (CTD^2) Network](https://www.cancer.gov/ccg/research/functional-genomics/ctd2).** These datasets are included in INS based on curated input files and are not enriched by APIs or other external resources.

### CTD^2 Dataset Workflow

All CTD^2 processing is handled within the `gather_ctd2_data.py` module and can be run as an independent process with the command:

```bash
python modules/gather_ctd2_data.py
```

NOTE: CTD^2 input data is not expected to change frequently. This module should only be run when dataset or file metadata needs to be updated.

1. **Process CTD^2 dataset metadata**
    - Loads a curated CSV of CTD^2 dataset metadata from `data/00_input/ctd2/`
    - Generates deterministic UUID5 values for each dataset based on source repository, title, and description
    - Saves the intermediate output as `ctd2_datasets.csv` in the versioned `data/01_intermediate/ctd2/` directory

2. **Process CTD^2 file metadata**
    - Loads a curated CSV of file metadata from `data/00_input/ctd2/`
    - Generates deterministic UUID5 values for each file based on file name, file type, and access level

3. **Map files to datasets**
    - Maps each file to a dataset using the curated `download_file_links` field
    - Validates the mapping by checking for unmapped files, datasets with no mapped files, and files mapped to more than one dataset
    - Saves the processed file metadata (with dataset UUIDs) as `ctd2_filedata.csv` in the versioned `data/01_intermediate/ctd2/` directory

## Process Curated Sources

**Some datasets in INS are sourced from curated or submitted input files.** These sources do not have an automated gathering pipeline — their curated TSVs are placed directly in the `data/01_intermediate/` directory and processed during the [Package Data](#package-data) step. Deterministic UUID5 values are generated for each dataset during packaging.

### DCEG Cohorts

Cohort datasets from the [NCI Division of Cancer Epidemiology and Genetics (DCEG)](https://dceg.cancer.gov/research/who-we-study/cohorts) are included in INS as curated datasets. The curated TSV is placed in a versioned `data/01_intermediate/dceg_cohorts/` directory and the `DCEG_COHORTS_VERSION` in `config.py` should be updated to match.

### NIH Figshare

NIH Figshare datasets are included in INS as a curated-only source, with no API gathering step. Place `figshare_datasets.tsv` in `data/01_intermediate/nih_figshare/{version}/` and update `NIH_FIGSHARE_VERSION` in `config.py` to match. Packaging writes `figshare_datasets_clean.tsv` to `data/02_output/nih_figshare/{version}/`.

The output retains all 17 curated columns, including `institute`, `PI_name`, `POC_name`, and `POC_email`; it does not add DCEG-specific cohort fields. Packaging regenerates `dataset_uuid` using UUID5 from `dataset_source_repo||dataset_source_id`, matching dbGaP. Because Figshare DOIs are stable, title edits do not change UUIDs. Release dates are retained without date reformatting. Semicolon-separated names, PMIDs, funding sources, assay methods, diseases, and related terms use the standard list cleaning. Input encoding fallback and output character-QA reports apply as for other curated sources.

### Mendeley Data

[Mendeley Data](https://data.mendeley.com/) datasets are included in INS as a curated-only source, with no API gathering step or processing module. Records are curated from the Mendeley Data search UI, filtered by type `Dataset` and funder `National Institutes of Health` with the search `Cancer`, then reviewed by hand. Place `mendeley_datasets.tsv` in `data/01_intermediate/mendeley/{version}/` and update `MENDELEY_VERSION` in `config.py` to match. Packaging writes `mendeley_datasets_clean.tsv` to `data/02_output/mendeley/{version}/`.

 `dataset_source_id` is the versioned Mendeley DOI (e.g. `10.17632/t4k5kj3cxr.1`), and `dataset_uuid` is UUID5 generated from `dataset_source_repo||dataset_source_id`.

Packaging constructs `dataset_source_url` as the version-specific Mendeley page (e.g. `https://data.mendeley.com/datasets/t4k5kj3cxr/1`) and puts the DOI resolver URL first in `study_links`, retaining other curated links without duplicates. The curated input may omit `study_links`. Invalid or unversioned Mendeley DOIs raise an error rather than producing an incorrect URL. Non-ASCII description characters are preserved as numeric HTML references so scientific symbols and units survive INS's ASCII-only description processing.

### NCCR Data Platform

Datasets from the [NCI Childhood Cancer Data Initiative (CCDI) National Childhood Cancer Registry (NCCR) Data Platform](https://nccrdataplatform.ccdi.cancer.gov/home) are included in INS as curated datasets. The curated TSV is placed in a versioned `data/01_intermediate/nccr/` directory and the `NCCR_VERSION` in `config.py` should be updated to match.

### DCTD Datasets

Datasets from the [NCI Division of Cancer Treatment and Diagnosis (DCTD)](https://dctd.cancer.gov/data-tools-biospecimens/data) are included in INS as curated datasets. The curated TSV is placed in a versioned `data/01_intermediate/dctd/` directory and the `DCTD_VERSION` in `config.py` should be updated to match.

## Curate Resources

**This independent step manages the curation and packaging of NCI research resources for INS.** Resources represent tools, datasets, databases, and other research aids curated for the cancer research community.

Resource curation is managed through a curated TSV file at `data/01_intermediate/resources/resources_{date}.tsv`. After edits are made to this file (adding, updating, or removing resources), the packaging module processes it into the final output.

### Resource Packaging Workflow

All resource packaging is handled within the `package_resources.py` module and can be run as an independent process with the command:

```bash
python modules/package_resources.py
```

1. **Read curated resources TSV**
    - Automatically finds the most recent `resources_{date}.tsv` in `data/01_intermediate/resources/`
    - Handles common Excel encoding artifacts (BOM, cp1252 fallback, whitespace)

2. **Auto-correct formatting**
    - Ensures the `type` column is set to `resource` for every row
    - Deduplicates and alphabetically sorts values within semicolon-separated fields (tool type, research area, etc.)

3. **Generate deterministic UUIDs**
    - Stamps each row with a deterministic UUID5 based on `resource_source_id`
    - Checks for duplicate UUIDs (critical error if found)

4. **Validate data quality**
    - Checks for duplicate `resource_source_id` values, malformed IDs, blank required fields, and non-ASCII characters
    - Generates an issue report distinguishing auto-corrected issues from those requiring manual curation

5. **Save outputs**
    - Writes the processed TSV to `data/02_output/resources/resources_{date}_processed.tsv`
    - Writes a detailed issue report (with field completion summary and facet value counts) to `reports/resources/resources_{date}_issue_report.txt`

## Package Data

**This step standardizes, validates, and exports all data gathered from other steps of the process.**

### Data Packaging Workflow

All final data packaging steps are handled within the `package_output_data.py` module and can be run as an independent process with the command:

```bash
python modules/package_output_data
```

1. **Load data and scan curated files**
    - Loads intermediate files from each gathering step. Curated files (dbGaP, SRA, DCEG, NIH Figshare, Mendeley Data, NCCR, DCTD, CTD^2) are used when available
    - Curated files are read in whichever encoding Excel saved them: UTF-16 ("Unicode Text"), UTF-8 with or without BOM ("CSV UTF-8"), or cp1252 ("Text (Tab delimited)")
    - Scans curated files for damage from Excel saves before any cleaning:
        - `?` between letters (e.g. `ROR?t`), where Excel replaced a character it could not save
        - Garbled text (e.g. `cafÃ©`), where UTF-8 text was read as cp1252
        - U+FFFD (�) replacement characters
    - Findings are printed and saved to `reports/special_characters/specialCharacterCuratedScan_{date}.csv` with the source file, Excel row, and column so they can be fixed in the curated file. No report is written when nothing is found.

2. **Finalize columns in output files**
    - Adds a `type` column and fills with appropriate values required for data loading(e.g. `program` or `project`)
    - Specifies columns and ordering for all files. These can be configured within `config.py`

3. **Standardize characters**
    - Decodes HTML character codes (e.g. `&#237;` to `í`, `&amp;#945;` to `α`). Dataset `description` and `experimental_approaches` fields keep HTML codes for rich-text display
    - Removes HTML tags (e.g. `<i>`, `<sup>`, `<math xmlns="...">`) from columns listed in `html_tag_cols` in `config.py`, keeping the enclosed text. MathML LaTeX annotations are dropped so formulas are not repeated
    - Normalizes non-standard characters:
        - Keeps accented Latin and Greek letters (e.g. `í`, `ł`, `β`) and common scientific symbols (`° ± × µ ≤ ≥`, superscript and subscript digits)
        - Maps typographic characters to ASCII (e.g. curly and double quotes to `'`, en/em dashes to `-`, non-breaking spaces to spaces)
        - Replaces tabs and line breaks with a single space and removes other control characters
        - Replaces U+FFFD replacement characters (�) with a `?` placeholder
        - Reduces `description` and `experimental_approaches` fields to ASCII
    - Columns listed in `exclude_special_char_processing` in `config.py` are not normalized

4. **Perform special handling steps**
    - Removes any publications with a publication date more than 365 days before the associated project start date
        - This helps to address the over-citation issue occasionally encountered when authors cite inappropriate grant support. See [this 2023 Office of Extramural Research article](https://nexus.od.nih.gov/all/2023/10/05/reminders-about-when-to-cite-an-nih-grant-in-a-paper-overcite-oversight/) for more details on the issue.
        - Any publications removed in this process are saved in a `removedEarlyPublications.csv` in the `reports/../packagingReports` directory.
        - The 365-day buffer can be modified within `config.py`

5. **Validate and save final outputs**
    - Validates that files do not contain duplicates or other inconsistencies
        - NOTE: Nodes with many-to-many relationships (e.g. `publications`) will have duplicate records where all values are identical **except** for the linking column (e.g. `project.project_id`). This is intentional.
    - Validates that all list-like columns are separated by semicolons
    - Generates a list of enumerated values for each column specified in `config.py`. These can be used to update the [INS Data Model](https://github.com/CBIIT/ins-model) before loading.
    - Saves all final outputs as TSV files in the `data/02_output` directory. These are ready for INS data loading.
    - The dbGaP/GEO/SRA writers reapply the retained IOTN-only overlay before saving. This does not change source loading or the other packaging steps; see [IOTN Catalog Workflow](#iotn-catalog-workflow).

6. **Check special characters in final outputs**
    - Scans every packaged TSV and prints a result for each question. Any "yes" is a **FAIL**, except the placeholder count, which is **INFO** only:
        - Is any file not plain UTF-8, or does it start with a byte order mark?
        - Are there any U+FFFD replacement characters (diamond question mark)?
        - Is there garbled text from encoding mix-ups (UTF-8 read as cp1252)?
        - Are there HTML codes (e.g. `&#237;`) outside dataset `description` and `experimental_approaches`?
        - Are there leftover HTML tags in columns configured for tag removal?
        - Are there characters outside the allowed set (ASCII, accented/Greek letters, approved symbols; ASCII only in description fields)?
        - Are there hidden control characters (tabs, line breaks) in values?
        - How many `?` placeholders stand in for a lost character (from source data or Excel corruption)?
    - Saves `specialCharacterOutputSummary_{date}.csv` (one row per file and check) and `specialCharacterOutputDetails_{date}.csv` (one row per finding, with record ID, Excel row, column, and snippet) in `reports/special_characters/`
    - No reports are written when nothing is found, and any earlier same-day reports are removed
    - Findings do not stop packaging. Review any FAIL results before loading.

## Validate Data

**This step builds a Data Validation Excel file with expected data values. It can be used to validate that data is loaded and displayed correctly in the INS UI.**

### Data Validation Workflow

All Data Validation Generation steps are handled within the `build_validation_file.py` module and can be run as an independent process with the command:

```bash
python modules/build_validation_file.py
```

1. **Load data from finalized TSV output files**
    - This reads final output TSVs to generate the validation file, but does not change or save the output TSVs.

2. **Build "Report Info"**
    - Each step will build a dataframe ready for export as a separate tab within the Excel output
    - Each tab within the Excel will represent a different type of information or validation
    - The first "report_info" tab lists basic versioning and timestamp information
    - This tab can be used to verify that the data version matches the data validation version

3. **Build "Single Program Results"**
    - Creates a table where each unique program is listed with total counts of associated projects, grants, and publications
    - Count of projects, grants, and publications should match counts on the INS Program Details Page or on the Explore page when a single program is selected within the filter

4. **Build "Single Project Results"**
    - Creates a table where each unique project is listed with total counts of associated grants and publications
    - Count of grants and publications should match counts on the INS Project Details Page

5. **Format and save all tables to Excel as separate tabs**
    - Excel file is saved in the versioned `reports/` directory with a timestamp noting when it was generated

### Data Loading Count Report

After packaging and any manual curation, run this lightweight, independent report
from the repository root:

```bash
python -m modules.build_output_report
```

The report is saved to
`reports/ins_dataloading_validation/ins_dataloading_validation_report_YYYY-MM-DD.txt`,
using the generation date (not the gathering override date). Rerunning on the same
day replaces that day's report. It reads only the final TSVs listed in
`OUTPUT_REPORT_FILES` in `config.py`; `OUTPUT_REPORT_PATH` controls the report path.

- Starts with the expected number of TSV files and the number of distinct load types.
- Shows `row_count` and `unique_ids` by load type (`program`, `resource`, `dataset`,
  `project`, `grant`, `publication`, and `file`), with totals at the bottom. Top-level
  `unique_ids` sums each file's distinct-ID count, retaining duplicates across files
  (including subset clones). This section is also printed to the console.
- Shows an aligned per-file table with `type`, `filename`, `dataset_source_repo`,
  `row_count`, and `unique_ids` columns. Dataset filenames repeat for each repository;
  IDs are distinct within each file/repository group. Non-dataset files use `NA`,
  blank repositories use `(blank)`, and header-only datasets use `(no rows)`.
- Groups version settings by category. The input list shows each path once, with
  aligned labels and paths and dataset repositories in the label (for example,
  `Datasets/CRDC, GDC`). The file breakdown and input list are ordered Programs,
  Projects, Grants, Publications, Filedata, Resources, then Datasets alphabetically
  by repository label.
- Flags missing or unreadable files, marks affected totals incomplete, and exits
  with code 1 after saving the report. Complete reports exit with code 0.

Row counts exclude headers and include duplicate IDs. Unique-ID counts exclude
blank IDs and use `OUTPUT_REPORT_ID_COLUMNS`: `program_id`, `resource_uuid`,
`dataset_uuid`, `project_id`, `grant_id`, `pmid`, and `file_id`, respectively.
These are expected counts, not automatically retrieved post-load counts.
Compare them manually with the loaded data. The manifest uses `sra_datasets.tsv`,
the manually curated `cedcd_datasets_curated.tsv` (`CEDCD_OUTPUT_CURATED_PATH`), and
`ctd2_datasets_curated.tsv`, rather than their alternative packaging outputs.
Resources use the configured pinned version or newest processed TSV.

## Check URL Health

**This independent QA step checks the external links in output TSVs before they are loaded to the site.** Broken or suspicious URLs are reported as Red / Yellow / Green so they can be fixed at the source.

### URL Health Workflow

All URL checks are handled within the `check_url_health.py` module and can be run as an independent process with the command:

```bash
python modules/check_url_health.py
```

NOTE: Run this **after** packaging so the newest output files are checked. Requests are sequential, so runtime scales with the number of unique URLs.

1. **Collect URLs from configured files**
    - Reads each TSV and URL column listed in `URL_HEALTH_TARGETS` in `config.py`
        - dbGaP, GEO, and SRA outputs are omitted by default because they contain thousands of templated URLs with little added value. Uncomment them in `config.py` to include them.
    - Splits semicolon-separated values, trims whitespace, and skips blanks
    - Checks each unique URL only once and tracks every file, column, and row where it appears
    - The resources target always points to the newest `resources_{date}_processed.tsv` unless `RESOURCES_VERSION` is set in `config.py`

2. **Check each URL**
    - Sends a `HEAD` request, falling back to `GET` if the server rejects `HEAD`
    - Follows redirects one hop at a time and records the full redirect chain, final URL, status, response time, and any connection error

3. **Classify each URL**
    - **Red (broken)**: 4xx/5xx status, DNS failure, timeout, refused connection, SSL error, or too many redirects
    - **Yellow (review)**: cross-domain redirect, redirect to the site homepage, redirect to a different page, long redirect chain, slow response, or a non-200 success status
    - **Green (healthy)**: 200 status with no redirect, or only a cosmetic redirect (`http` to `https`, added/removed `www.` or trailing slash)
    - Timeout, redirect limits, and the slow-response threshold can be tuned in `config.py`

4. **Report results**
    - Prints a summary table of Red / Yellow / Green counts by file, followed by flagged URLs grouped by file, class, and issue type
    - Saves `urlHealthReport_{date}.csv` in `reports/url_health/` with one row per unique URL, sorted Red first

## How to Use this Repository

### Accessing output files

**Note:** The raw output files for each release are also available as a `.zip` in the [Latest Release](https://github.com/CBIIT/INS-Data/releases/latest)

1. Go to the [data/02_output](data/02_output/) directory.
2. Open the folder named with the most recent date. This notes the date that the Programs file was received from ODS.
3. Open the folder named with the most recent gathered date. This notes the date that the data gathering pipeline was run.

    For example, the files within `data/02_output/` `2024-01-04/` `gathered-2024-01-10/` used a Program file received on January 4th, 2024 as the input into the gathering process run on January 10th, 2024.
4. Download the TSV files within this directory. These represent the latest, finalized data intended for loading into INS.

### Recreating the INS data gathering process

1. **Clone the repo to your local machine**
    - **Option 1**: Use the [built-in GitHub cloning method](https://docs.github.com/en/desktop/adding-and-cloning-repositories/cloning-and-forking-repositories-from-github-desktop) or a tool like [GitHub desktop](https://desktop.github.com/)
    - **Option 2**: Open the command terminal and navigate to the desired destination. Run the following:

    ```bash
    git clone https://github.com/CBIIT/INS-Data.git
    ```

2. **Set up the environment**
    - Create a virtual environment using [uv](https://docs.astral.sh/uv/getting-started/installation/) (recommended) or standard Python:

    ```bash
        # Option 1: uv (recommended)
        uv venv .venv

        # Option 2: standard Python
        python -m venv .venv
    ```

    - Activate the environment:

    ```bash
        # Windows
        .venv\Scripts\activate

        # macOS/Linux
        source .venv/bin/activate
    ```

    - Install dependencies (replace `uv pip` with `pip` if not using uv):

    ```bash
        uv pip install -r requirements.txt
        uv pip install -e .
    ```

    - If you add a new dependency during development, install it and add the pinned version to `requirements.txt`:

    ```bash
        uv pip install <package-name>
        # Then manually add or update <package-name>==<version> in requirements.txt
    ```

      Only top-level packages are listed — uv resolves transitive dependencies automatically at install time.

3. **Add or update the input CSV from ODS**
    - If necessary, update the Qualtrics CSV received from ODS
    - Rename and place it in the `data/00_input/qualtrics/` folder
        - Name should be in the format `qualtrics_output_{version}_{type}.csv` (e.g. `qualtrics_output_2023-07-19_raw.csv`)
    - If the Qualtrics CSV is updated, also update the values for `QUALTRICS_VERSION` and `QUALTRICS_TYPE` in `config.py` to match the Qualtrics CSV as needed.

4. **Download the most recent** [**iCite Database Snapshot**](https://nih.figshare.com/collections/iCite_Database_Snapshots_NIH_Open_Citation_Collection_/4586573)
    - The file is a ~10GB zipped CSV and can take 2-4 hours to manually download
    - Place the file in a versioned raw data directory (i.e. `data/00_input/icite/{version}/icite_metadata.zip`)
    - Update the value of `ICITE_VERSION` in `config.py` to match the version directory name (e.g. `2023-11`)

5. **Get an NCBI API Key**
    - Follow [NCBI instructions](https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/) to register for an NCBI account and get an API key
    - Create a new file in the INS-Data root directory named `.env` and fill with the following:

    ```text
    NCBI_EMAIL = <your.name@nih.gov>
    NCBI_API_KEY = <API Key from NCBI>
    ```

    - Replace the values above (without <>) with your email and key
    - NOTE: Because `.env` is listed in `.gitignore`, this file will not be added to GitHub.
    - **Never commit API keys to GitHub. Keep them on your local.**
    - Failure to add a valid API key here will triple the time required for the PubMed API data gathering process.
    - Optional: To gather [Zenodo datasets](#gather-zenodo-datasets) with 100 records per page instead of 25, add a [Zenodo personal access token](https://zenodo.org/account/settings/applications/) as `ZENODO_API_TOKEN = <token>`. Zenodo datasets can be gathered without a token.

6. **Add or update the input CSVs from CEDCD and Vivli (optional)**
    - Reach out to the Cancer Epidemiology Descriptive Cohort Database ([CEDCD](https://cedcd.nci.nih.gov/)) team to ask if an updated CSV is available
    - If so, add the csv to a versioned input `00_input/cedcd/` folder
    - Update the `CEDCD_VERSION` in `config.py`
    - Run `python modules/gather_cedcd_data` to process the CSV before packaging.
    - **Vivli**: Download search results from [Vivli](https://search.vivli.org/) to `data/00_input/vivli/vivli_raw_datasets_{YYYYMMDD}.csv`, review to remove non-cancer studies, and update `VIVLI_VERSION` in `config.py`. Run `python -m modules.gather_vivli_data` before packaging. See [Gather Vivli Datasets](#gather-vivli-datasets) for details.

7. **Run the pipeline**
    - In the command terminal, run the main workflow from the INS-Data root directory with:

    ```bash
    python main.py
    ```

    - This will run the default workflow in order and save output files in locations defined in `config.py`. Packaging also processes optional dataset intermediates when available.
    - **OPTIONAL** - Instead of `main.py`, modules can be run as independent processes with the following commands:

        ```bash
        python modules/gather_program_data.py
        python modules/gather_grant_data.py
        python modules/build_program_project_stats.py
        python modules/gather_project_data.py
        python modules/gather_publication_data.py
        python modules/gather_geo_data.py
        python modules/gather_sra_data.py
        python modules/package_output_data.py
        python modules/build_validation_file.py
        ```

    - NOTE: If running modules independently, ensure that necessary output files from preceding modules already exist for the same start date (version)

8. **Gather/Curate dbGaP Datasets (optional)**
    - On the [NCBI dbGaP Advanced Search](https://www.ncbi.nlm.nih.gov/gap/advanced_search/), filter for "NIH Institute: NCI" and download the CSV with the "Save Results" button. Store this in `data/00_input/dbgap/study_{DBGAP_CSV_VERSION}.csv` where `DBGAP_CSV_VERSION` is the date of download
    - Update the `DBGAP_CSV_VERSION` in `config.py`
    - Obtain an updated GPA study list from a point of contact at the NCI Office of Data Sharing and store as `data/00_input/dbgap/gpa_tables/gpa_study_table.csv`
    - If needed, manually update the `gpa_doc_lookup_table.csv` in the same folder
    - Run the dbGaP gathering module:

    ```bash
    python modules/gather_dbgap_data.py
    ```

    - Merge the new gathered output with the previously curated dbGaP file:

    ```bash
    python modules/merge_curated_dbgap.py
    ```

    - Send the merge output to the curator. Review `updated`, `new`, and `old_only` rows, then save the result as `dbgap_datasets_merged_curated.tsv` in the versioned `data/01_intermediate/dbgap/` directory.
    - Run the data packaging module, which will auto-detect and use the curated version if available:

    ```bash
    python modules/package_output_data.py
    ```

    - Place applicable subset CSVs (e.g. `CRDC_subset_{version}.csv`, `GDC_subset_{version}.csv`) in `data/00_input/dbgap/`, then run `gather_dbgap_subset_clones.py` after packaging. The standalone IOTN application also regenerates curated dbGaP clones.

9. **Process CTD^2 Datasets (optional)**
    - This step is only needed when CTD^2 dataset or file metadata changes
    - Place curated CSVs (`ctd2_datasets_{version}.csv` and `ctd2_filedata_{version}.csv`) in `data/00_input/ctd2/`
    - Update the `CTD2_VERSION` in `config.py`
    - Run the CTD^2 module:

    ```bash
    python modules/gather_ctd2_data.py
    ```

10. **Add or update curated source files (optional)**
    - **DCEG Cohorts**: Place the curated TSV as `dceg_datasets_curated.tsv` in a versioned `data/01_intermediate/dceg_cohorts/` directory. Update `DCEG_COHORTS_VERSION` in `config.py`.
    - **NCCR Data Platform**: Place the curated TSV as `nccr_datasets_curated.tsv` in a versioned `data/01_intermediate/nccr/` directory. Update `NCCR_VERSION` in `config.py`.
    - **NIH Figshare**: Place `figshare_datasets.tsv` in `data/01_intermediate/nih_figshare/{version}/`. Update `NIH_FIGSHARE_VERSION` in `config.py`. Packaging writes `figshare_datasets_clean.tsv` in the matching versioned output directory.
    - **Mendeley Data**: Place `mendeley_datasets.tsv` in `data/01_intermediate/mendeley/{version}/`. Update `MENDELEY_VERSION` in `config.py`. Packaging writes `mendeley_datasets_clean.tsv` in the matching versioned output directory.
    - **DCTD Datasets**: Place the curated TSV as `dctd_datasets_curated.tsv` in a versioned `data/01_intermediate/dctd/` directory. Update `DCTD_VERSION` in `config.py`.
    - Curated sources are processed automatically during the [Package Data](#package-data) step.
    - When saving curated TSVs from Excel, use **Unicode Text** to keep all characters. **Text (Tab delimited)** replaces characters such as `β` or `≤` with `?`.
    - After packaging, review any reports in `reports/special_characters/` and fix flagged values in the curated files.

11. **Update datasets that do not require inputs (optional)**
    - **Dryad**: Update `DRYAD_VERSION` in `config.py` to gather a fresh API snapshot. The existing raw results and PMID cache are reused when the version is unchanged.
    - Run the Dryad gatherer and package its intermediate output:

    ```bash
    python modules/gather_dryad_data
    python modules/package_output_data
    ```

    - Project and program intermediates are used to map DOCs when available; the Dryad search itself requires no input files. See [Gather Dryad Datasets](#gather-dryad-datasets) for details.
    - **Zenodo**: Update `ZENODO_VERSION` in `config.py` to gather a fresh API snapshot, then run the Zenodo gatherer and package its intermediate output. As with Dryad, existing raw results and the PMID cache are reused when the version is unchanged. See [Gather Zenodo Datasets](#gather-zenodo-datasets) for details.

    ```bash
    python -m modules.gather_zenodo_data
    python -m modules.package_output_data
    ```

12. **Check URL health before loading (optional)**
    - Review `URL_HEALTH_TARGETS` in `config.py` and run the URL health check against the packaged outputs:

    ```bash
    python modules/check_url_health.py
    ```

    - Review Red and Yellow URLs in the console summary or `reports/url_health/urlHealthReport_{date}.csv` and fix them in the source data as needed

13. **Apply IOTN after initial packaging or when studies are missing**
    - Curate the IOTN tags file as `data/00_input/iotn/INS_IOTNCatalog_tags_{version}.csv` (see [Curating the IOTN Tags File](#curating-the-iotn-tags-file)) and update `IOTN_CATALOG_VERSION` in `config.py`
    - If the tags file lists dbGaP studies that INS does not have, download an [NCBI dbGaP Advanced Search](https://www.ncbi.nlm.nih.gov/gap/advanced_search/) CSV that includes them as `data/00_input/iotn/dbgap_additional_studies_{version}.csv`
    - Package first, apply IOTN, then package again so normal character QA checks the enriched dbGaP, GEO, and SRA outputs:

    ```bash
    python modules/package_output_data
    python modules/apply_iotn_catalog_tags
    python modules/package_output_data
    ```

    - Retain `data/01_intermediate/iotn/{version}/iotn_overlay.tsv`. Subsequent packaging preserves IOTN offline. Run the application again if packaging warns about newly missing IOTN metadata, or after a dbGaP refresh to regenerate clones.
    - Review coverage and field changes in `reports/iotn/{version}/`. For character findings, use the normal packaging reports in `reports/special_characters/`. The optional `build_validation_file.py` workbook covers programs, projects, grants, and publications, not dataset coverage.

## Testing

Tests are located in the `tests/` directory and use [pytest](https://docs.pytest.org/). Each test file corresponds to a module in `modules/`.

### Running Tests

Run all tests with coverage and verbose output:

```bash
pytest --cov=modules -v
```

Run a single test file:

```bash
pytest tests/test_gather_project_data.py -v
```

### Live API Smoke Tests

Some tests are marked with `@pytest.mark.live_api` and make real calls to external APIs (NIH RePORTER, PubMed, GEO, dbGaP, SRA, Dryad, Zenodo, Harvard Dataverse) to verify they are reachable and returning expected response schemas. These run by default with `pytest` and take a few seconds.

To run only the live API tests:

```bash
pytest -m live_api -v
```

To skip them (e.g., when offline):

```bash
pytest -m "not live_api"
```

### Environment Checks

The test suite includes checks that `NCBI_API_KEY` and `NCBI_EMAIL` are set in your `.env` file. These are grouped with the `live_api` marker and run by default locally. If these variables are missing, those tests will fail with a message pointing to the setup instructions. They are skipped in CI where `.env` is not available.

## Errors and Warnings

### PMID 500 Error

During the PMID gathering step, you may see an error of the form

```text
Received a 500 error for <project_id>. Retrying after 2 seconds. Attempt <n>/5
```

This error is caused by issues with the NIH RePORTER API.
When we previously had this issue, we sent a message to [NIH RePORTER support](mailto:report@mail.nih.gov), and they fixed the problem.

### PubMed Index out of Range

During the PubMed data gathering step, you may see an error of the form

```text
Error fetching information for PMID <pmid>: list index out of range
```

This error can be safely ignored.
The out of range list indices come from NIH RePORTER returning old PMID's.
These PMID's are generally from before the year 2000 and would be ignored later in the script even if they were gathered.

### Peak Usage

If the NIH RePORTER API is unresponsive, it could be because the API is receiving too many requests at a time.
It could be worth trying to run this data gathering script during a time when the API is likely to receive fewer requests, such as overnight.
