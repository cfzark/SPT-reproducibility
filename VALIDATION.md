# Validation of the SIM release

The reference values come from the seven-variable, three-nodal-group SCAN-B → METABRIC analysis. All checks used the paper's R 4.3.3 environment.

| Check | Result |
|---|---|
| Derivation from the public annotation files | Both regenerated clinical tables matched the manuscript analysis inputs byte for byte. Their SHA-256 values are listed in `data/analysis_input_hashes.csv`. |
| Draw membership and order | All 1,203 METABRIC training sets and their held-out patient indices matched the study checkpoints. |
| Fresh clinical fits | The first 100- and 250-patient draws in fold 1 were refitted, including source learners. Native predictions matched the saved predictions exactly. Fits with a native failure had the same status in both runs. |
| Clinical scoring from frozen predictions | For fold 1, 36 months, n=250, full follow-up, all 100 draws and all 2,000 bootstrap resamples reproduced the reference Brier and AUC arrays and paired differences to tolerance 1e-12. |
| Aggregation from frozen bootstrap arrays | All 210 mean/SE rows, 195 paired rows, 210 fallback-count rows and nine fold summaries matched the reference to tolerance 1e-12. |
| Nodal gradients | Replaying the bootstrap on the 300 frozen n=250 draws reproduced all 24 rows, including observed risk differences, predicted differences, RMSE and interval endpoints, to tolerance 1e-12. |
| Clinical displays | The two main LaTeX tables and three supplementary clinical table fragments were regenerated from the reference summaries. The numerical entries were unchanged when the Table 2 note and Table S10 caption were aligned with the submission PDFs. The training-size figure was rendered. |
| Simulation smoke test | G2 A, log-logistic, replication 1. All 45 Brier, AUC and Uno C values from SPT, T-GAM, Target Cox, Cox-RCS and Oracle matched the frozen metrics across the three horizons. |
| Public package interface | R CMD check --no-manual returned Status: OK for the distributed 0.2.0 source tarball. Package regression tests covered the three existing learners and the external probability interface. Matched external and built-in Cox sources yielded the same target-CV choice and matching predictions. The external-risk example using the two public cohorts ran successfully. |

Validation combined fresh fits on two draws with checks using saved study results and locally available dependencies. The full 1,203-set clinical refit, full simulation suite, and fresh installation from CRAN and GitHub remain unverified for this release.
