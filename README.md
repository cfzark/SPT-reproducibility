# Source Projection Transfer · SIM reproduction

This release accompanies the fixed-horizon survival prediction manuscript using SCAN-B → METABRIC. Run all commands from this directory. The archive includes the split map, estimation code, and aggregate reference summaries. Rebuild patient-level analysis inputs locally using the instructions in [data/README.md](data/README.md).

## See the paper's clinical results

```bash
python render_realdata.py
```

This reads the aggregate reference CSVs and writes to `output/displays`. Python needs NumPy and Matplotlib. The table previews use pdflatex, booktabs, mathptmx, xcolor and Ghostscript. The principal outputs are full_followup/clinical_table.tex and its PDF, budget_full_followup.pdf, and nodal_gradient.tex and its PDF. The renderer also generates supplementary LaTeX fragments for cohort counts, native fits, and source learner comparisons.

## Refit the clinical analysis

Download the four source files and regenerate the two analysis tables under `output/clinical_inputs` using [data/README.md](data/README.md) before running the clinical fits. The package example uses the same inputs.

The original R environment and versions are listed in config/package_versions.csv. The full simulation comparison additionally uses third-party implementations with pinned source revisions and hashes. See [THIRD_PARTY.md](THIRD_PARTY.md). Installation of dependencies may need internet access and a compiler.

```bash
Rscript setup.R cran
Rscript setup.R authors
Rscript run_realdata.R example
```

The example fits the three source learners, then evaluates the first 250-patient draw from outer fold 1 at 36, 48 and 60 months. It prints the mean SPT-GAM test risk at each horizon. For clinical fitting alone, the R code uses mgcv, survival, nnet, digest, jsonlite, RcppArmadillo and the pinned survkl implementation. The Trans-Cox R backend is included.

```bash
Rscript run_realdata.R all
python render_realdata.py output/clinical output/refitted_displays
```

The full run is compute-intensive. The driver executes the stages serially. To parallelize on a compute cluster, inspect run_realdata.R for the task ranges and finish each stage before its consumers. Set SPT_RESULTS to choose an output directory. Use a fresh directory for a different analysis or input dataset. The default example and full run write to separate locations.

| Design item | Paper specification |
|---|---|
| Cohorts | SCAN-B source, 2,648 patients. METABRIC target, 1,815 patients. [Variables, provenance and raw-data reconstruction](data/README.md) |
| Outcome | All-cause mortality by 36, 48 or 60 months |
| Training design | Three fixed test folds of 607, 605 and 603 patients. Within each training pool, 100 orderings give nested samples of 100, 250, 500 and 1,000. One additional fit uses each full training pool. |
| Models | Nine main methods, plus SPT-Cox, SPT-NN, the two corresponding direct sources, and training-set KM. Direct-GAM in the CSVs is Source-GAM in the paper. |
| Cox follow-up | Cox models use all observed follow-up in the training data. The target Cox implementations retain finite, usable coxph fits with the designated monotone-likelihood warning. |
| Failures | SPT-GAM → T-GAM → training KM. Target spline and transfer Cox methods → Target Cox → training KM. score.R defines the entire method-specific chain. All attempted draws enter evaluation. |
| Inference | Fixed fitted predictions, 2,000 within-fold patient bootstrap samples, re-estimated censoring weights and equally weighted folds. Paired CSVs report SPT-GAM minus the comparator for both metrics. The main table reverses the Brier difference to express improvement. |
| Nodal analysis | At n=250, observed differences use separate test-group Kaplan–Meier estimates. Bootstrap resampling is stratified by fold and nodal group. |

After a full run, compare `full_followup/mean_se.csv`, `full_followup/paired_differences.csv`, `full_followup/fallback_counts.csv`, `full_followup/folds.csv`, and `node_gradient.csv` with their counterparts under `reference/clinical`. The KM row reports Brier only. Reference files contain aggregate results.

## Use the R package on these data

```bash
R CMD INSTALL software/SPT_0.2.0.tar.gz
Rscript package_example.R
```

The example evaluates a 36-month SCAN-B model on METABRIC, passes the estimated probabilities to `spt_external_source()`, and predicts mortality in the first held-out METABRIC fold. It uses the full training pool and fixes tau at 0.5 to illustrate the public API. Use `run_realdata.R` to reproduce the manuscript's cross-validation, smoothing diagnostics, and fallback counts. The package stops when a GAM fit fails its smoothing checks. The study workflow uses the fallback rules listed above.

## Simulation

```bash
Rscript run_simulation.R G2 1 1 output/sim_A T-GAM,SPT,Target-Cox,Cox-RCS,Oracle
Rscript run_simulation.R structural_D 4 1 output/components_D all
Rscript run_simulation.R large_n 4 1 output/large_D all 2000
python plots/components.py output/components.pdf
python plots/large_n.py
```

Each fitting command runs one replication and writes `metrics.csv`. To reproduce the simulation design, use the cells in `config/simulation_cells.csv`, replications 1–100, and `all` for the methods configured for each design in `R/scope.R`. The level, shape, and reverse designs use the G2 agreement cells for each distribution. The `structural_D` design uses the G2 setting D cells. The `large_n` design uses log-logistic D at target sizes 500, 1,000, 2,000, 4,000, and 10,000. `collect_results.py` groups the supplied metrics files by horizon quantile. The figure scripts read the saved replication contrasts and large-sample summaries. `reference/simulation_main.csv` contains horizon-averaged performance and Monte Carlo SEs.

## Release checks

See [VALIDATION.md](VALIDATION.md) for the refitting and scoring checks. Run `sha256sum -c MANIFEST.sha256` to verify the extracted files.
