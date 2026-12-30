# Gene–drug links

Start in `src` with Python 3.11 or newer and curl. The project uses paths relative to this directory and has no dependency on the previous project folder.

## Run the refresh

```bash
python -m pip install -r requirements.txt
python download_opentargets.py
python download_chembl37.py
python drug_links.py --mode sqlite
python validate.py sqlite
```

Run the first notebook from `src` for the same workflow and a gene lookup. Notebook 1 exports an editable gene list to `outputs/query.csv` and `outputs/circle.json`. MR and manuscript analyses read SQLite results first, then API, then the baseline. The selected file is printed. The CMAP, TWAS, MR, manuscript and IBD analyses need their own study data and optional Python packages. Set DRUG_DATA_DIR for study files and CHEMBL_PROCESSED for IBD working files.

For Slurm, submit from the project root with `sbatch src/hpc_runs/download.sh` on a network-enabled node. After it finishes, run `sbatch src/hpc_runs/refresh.sh`. Activate the Python environment before submission. The CHEMBL jobs in that directory are separate exploratory IBD analyses.

## Source files

- `data/Proteins_Drugs_20250321.xlsx` supplies the four baseline sheets and historical cancer flags. The old combined sheet excluded Open Targets. Run `python drug_links.py --mode baseline` for a normalized comparison. No raw files are needed for baseline mode.
- [ChEMBL 37](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/) uses `data/chembl37/chembl_37.db`. The downloader resumes range requests and checks the compressed archive against the [published SHA-256](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/checksums.txt) before extraction. Allow 40 GiB free. Only run one downloader at a time. For a separate temporary route, use `python fetch_chembl37.py`, `python drug_links.py --mode api` and `python validate.py api`. This checks the API release and record counts. The cached API files remain usable after the public API changes.
- `DrugBank/xml_202511.zip` contains `drugbank_all_full_database.xml.zip` and then `full database.xml`. XML metadata reports version 5.1 and export date 2025-01-02. Only human target polypeptides with taxonomy ID 9606 are included. Drug groups, actions and full indication text are retained. No new scispaCy terms are inferred.
- `TTD/` uses the P1-01 target file, P1-02 drug file, P1-05 disease file and P1-07 mapping workbook. The text headers identify 10.1.01, January 10 for targets and drugs and March 30, 2024 for diseases. Disease phase is separate from maximum drug status.
- [Open Targets 26.12](https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/) combines drug mechanisms and clinical targets by drug and Ensembl ID. The target table supplies approved symbols. The molecule table supplies names and stage. Clinical indications use disease names and retain their stages in ot_indications.

## How to read the outputs

Each mode has its own folder under `outputs`.

- `pairs.csv` has one row per gene symbol and source drug ID, with source names and counts. ChEMBL and Open Targets can share IDs. There is no crosswalk for DrugBank and TTD IDs. Counts of IDs do not measure unique active ingredients.
- `evidence.csv` keeps source records, action, target type and indications. ChEMBL uses human protein mechanisms with molecule phase at least 1. Gene symbols come from component GENE_SYMBOL records. Family and complex members represent target membership and may lack direct single-protein evidence. Filter Type to SINGLE PROTEIN for the corresponding ChEMBL subset. Indications are aggregated by parent molecule. Indications do not prove a particular gene mediates the disease effect.
- `source_changes.csv` compares each source to the normalized workbook. Differences reflect source updates and mapping choices. `chembl_changes.csv` contains the ChEMBL subset. Validation also compares SQL and API keys if both runs exist.
- `missing_keys.csv` and `unresolved_labels.csv` retain records excluded from pair counts. ChEMBL pipe lists and TTD semicolon lists are expanded. The symbol check is syntactic. TTD includes nonhuman targets and is not restricted to verified human HGNC symbols.
- The historical NCI Cancer Drugs field is carried forward only for matched source IDs with consistent flags. Blank means unknown. The two historical indication headings retain the workbook convention for approved and trial TTD disease rows. Use the raw indication, Disease, Phase and ot_indications fields for source-specific interpretation.

Raw and derived data are excluded from Git. Keep the licensed DrugBank archive and derived exports local.
