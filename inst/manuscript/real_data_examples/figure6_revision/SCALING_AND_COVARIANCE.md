# Source review: scaling and covariance regularization

The inner and outer `standardize` choices do different jobs.

The outer option acts at the start of `R/susieLMM.R`, where X is centered and
optionally column-scaled once. The code preserves those scale factors and
maps the final coefficients back to the input units. Both choices are
supported and tested. Commit `7ccf3b1` (2026-03-03, “make standardization an
option”) deliberately added the option with FALSE as its default. The commit
does not give a more detailed historical reason for choosing that default.
Preserving the learned fingerprint units is a valid choice; the dictionary
columns already have nearly equal scales in this example.

Inside the algorithm, the data passed to SuSiE are W X and W y, with W
changing as the variance components change. The coefficient beta is still
in the original, or once-standardized, X coordinate system. The inner
`standardize=FALSE` preserves that interpretation, the prior, and the warm
start across iterations. Column-standardizing W X again would give different
predictor-specific scales at every variance update. To retain the same model,
one would have to transform the prior and stored posterior appropriately.
Simply changing the inner argument to TRUE is therefore not a valid repair.

The Figure 6 exploration leaves the package and inner settings unchanged.
It compares the outer setting in a paired 12-condition pilot spanning all
four doses, while the matched main arms consistently preserve dictionary
units. The cached implementation changes only the shared eigen-decomposition
and design rotation, and is checked against the installed function for both
outer settings.

The paired 12-condition pilot completed successfully. Outer TRUE versus FALSE
gave identical susieLMM credible sets in all 12 conditions. The maximum
individual PIP difference across the pilot was 0.008114; the mean absolute
PIP difference within a condition was 0.0000135--0.0000178. All final fits
converged, and both raw methods reproduced the accepted credible sets in
all 12 conditions. Thus scaling is not the explanation for the primary
comparison, within this pilot. Retaining outer FALSE is justified.

There is also a separate restriction imposed by the covariance estimator.
Writing the estimated correlation as

    Sigma_hat = lambda I + (1 - lambda) R,

the fitted covariance is

    V = sigma_e2 I + sigma_g2 Sigma_hat
      = (sigma_e2 + lambda sigma_g2) I + (1-lambda) sigma_g2 R.

With nonnegative variance components, the R coefficient as a fraction of
total diagonal variance can never exceed `1-lambda`. In the primary chemical
input, lambda = 0.8771598, so this upper bound is about 0.12284. Increasing the
ratio sigma_g2/sigma_e2 cannot remove the diagonal regularization already
inside Sigma_hat. This explains why a ratio at its numerical upper boundary
does not imply a covariance that is almost entirely strongly correlated.

Supplying unshrunk R instead expands the covariance family: the fitted
sigma_e2 controls its diagonal regularization, while sigma_g2 scales R.
It may improve inference if the fixed shrinkage floor is excessive for this
likelihood; it may also overfit covariance-estimation noise. That is why the
exploration includes both kernels in the same held-out-null and injected-
signal validation, rather than assuming that less shrinkage is better.

The two matrices have the same eigenvectors. Consequently, the additional
arm can be computed with eigenvalues `(eigenvalue_hat-lambda)/(1-lambda)`
and the same rotated dictionary, with tiny negative roundoff clipped to zero.
No new approximation to the likelihood is introduced by that reuse.
