# Clinical analysis data

The preparation script generates two UTF-8 complete-case analysis tables on the reader's machine. The manuscript's training draws use the original row order. This archive distributes the split map and aggregate cohort counts.

| Field | Definition |
|---|---|
| id | Public study record identifier |
| age, size | Age at diagnosis in years and tumor size in millimeters |
| node | Number of positive lymph nodes grouped as 0, 1–3 or ≥4 (stored as 0, 1-3, 4+) |
| grade | Histologic grade 1, 2 or 3 |
| er, pr, her2 | Receptor status, 1 for positive and 0 for negative |
| Y, delta | Observed follow-up in months and event status, 1 for all-cause death and 0 for censoring |

**SCAN-B** contains 2,648 patients from the two platforms in GSE96058. The preparation script removes replicate samples and takes records with explicit NodeNegative, 1to3 or 4toX status. This excludes the 57 SubMicroMet records whose positive-node count cannot be recovered. Original follow-up in days is divided by 30.4375. Cite Brueffer et al. (2018). [GEO study and downloadable series matrices](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058)

**METABRIC** contains 1,815 patients. Patient and sample annotations are matched on PATIENT_ID. Overall survival comes from OS_MONTHS and OS_STATUS. The three nodal groups use LYMPH_NODES_EXAMINED_POSITIVE. Cite Curtis et al. (2012) and Pereira et al. (2016). [cBioPortal study and downloads](https://www.cbioportal.org/study/summary?id=brca_metabric)

**Outer folds.** The original partition was generated on 1,816 target records. In `outer_split.csv`, `target_row` is the one-based row of `METABRIC.csv` and is missing for the excluded patient. Preserving this position reproduces the training-pool permutations. The manuscript's analysis uses this split map.

## Regenerate the analysis inputs

Save the following four files with their original filenames in a local directory such as `output/raw`. The METABRIC links are pinned to the DataHub revision used in the study. The SCAN-B parser reads the annotation headers of the compressed series matrices.

- [GSE96058-GPL11154_series_matrix.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/GSE96058-GPL11154_series_matrix.txt.gz)
- [GSE96058-GPL18573_series_matrix.txt.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96058/matrix/GSE96058-GPL18573_series_matrix.txt.gz)
- [data_clinical_patient.txt](https://media.githubusercontent.com/media/cBioPortal/datahub/026a269c6946f41815481af3263d2539db91fbb2/public/brca_metabric/data_clinical_patient.txt)
- [data_clinical_sample.txt](https://media.githubusercontent.com/media/cBioPortal/datahub/026a269c6946f41815481af3263d2539db91fbb2/public/brca_metabric/data_clinical_sample.txt)

From the release root, run the following command with Python 3.10 or later.

```bash
python clinical/prepare_data.py output/raw output/clinical_inputs
```

`raw_input_hashes.csv` identifies the four source files. The script verifies the regenerated tables against `analysis_input_hashes.csv` before writing either table. Clinical entry points read `output/clinical_inputs` by default. Set `SPT_CLINICAL_DATA` to use a different local directory containing the two verified tables. Keep downloaded files, regenerated tables, and patient-level predictions outside any shared archive.
