# Figure 5 and supplementary maximum-PIP tests

`figure5_job.sh` renders the current maximum-PIP density and Top-K panels
from `summary/maximum_pip_density.csv` and `summary/top_k_accuracy.csv`.
The tests and densities use verified paired fivefold fits for 2110 NTCs
and 4098 fingerprints, produced by `../jost_crossfit/`.

`job.sh` runs `analyze.R` on the saved paired PIP matrices. It computes the
paired maximum-PIP signed-rank and sign tests, and the reflected Gaussian
maximum-PIP density with bandwidth 0.02. The total-PIP and paired CDF tests
remain in the computation only to reproduce the original three-test Holm
adjustment explicitly reported in the supplement. Their unused density
plots and historical aggregate tables are excluded from Git.

`paired_cell_tests.csv` and `multiplicity_adjusted_tests.csv` preserve the
reported inference and its adjustment. Tests are conditional on fixed
normalization, dictionary and covariance fits; cells share preprocessing
and overlapping covariance-training folds. These nominal tests do not
establish full-pipeline calibration. Individual-cell details remain in scratch.

Run all computation in Slurm with account/QoS `fdfm_caris_ben`.
