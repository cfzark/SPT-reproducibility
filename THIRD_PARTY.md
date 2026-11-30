# Comparison implementations

Author implementations are obtained at pinned commits by `Rscript setup.R authors`. The analysis tables derived from SCAN-B and METABRIC are documented in [data/README.md](data/README.md).

- CoxTL: YUYING-LU/CoxTL, commit cb2b95b80eda0a2fcc1ba3349a3e03158d42e11a. Density-ratio weighting and native five-fold tuning. The adapter records tuning metadata in the returned fit.
- CoxKL: UM-KevinHe/survkl, commit 6d9d776f7f551e192654e4cab3f1a85cc69b3d51.
- POTL-Cox: yugu-stat/POTL, commit ab9da45d27e5ca37d3445a782ef3d77a67e34d88; application EM.cpp and its three headers. Native profile-likelihood selection.
- DiscreteKL: UM-KevinHe/DiscreteKL, commit d742aa71795b6cf0f575a79f4309cd0bbb72d146.
- Trans-AFT: YuZhengyang-CUEB/Trans-AFT, commit 75b56ca057ee446cbafc6838b7417a240945bd53. Native penalty selection; target-training residual KM gives absolute risks.
- TransCox: the study uses an R backend based on Ziyi Li's TransCox 0.1.1, with BIC tuning. The backend and its required R functions are in `R/transcox.R`. The upstream package also provides a Python backend. The included upstream `DESCRIPTION` lists GPL-2 and the included `LICENSE` text is GPL-3.

Third-party files retain their upstream licenses. `config/author_sources.json` records the download paths and SHA-256 values. Release validation used locally available dependencies. `R/nn.R` and the SPT estimator contain this project's implementations.
