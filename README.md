# MODtest 1.1.1

**MODtest** compares multivariate distributions across two or more independent
groups. It implements the methods in *Maximum-of-Differences Test for Comparing
Multivariate K-Sample Distributions* by Wei Lan, Long Feng, Runze Li and
Chih-Ling Tsai.

For each observation, the tests compare the proportions of neighbors inside
and outside its group. A neighbor is an observation within a common Euclidean
distance threshold. Both tests estimate a separate variance at each center.
Groups can have unequal sizes.

- **MOD** takes the largest squared standardized contrast. Its Gaussian
  calibration accounts for overlap between neighborhoods and the group sizes.
- **CA-MOD** applies a linear adjustment before taking the maximum. It uses
  the finite-sample critical value by default. The limiting Gumbel calibration
  is also available.

[Replication guide](REPLICATION.md) · [Data sources](DATA_SOURCES.md) · [中文安装说明](UPLOAD.md)

## Installation

The package requires R 4.1 or later and uses only packages distributed with R.
The R implementation requires no compiler or Python installation.

From a local checkout, run the following commands in the project root.

```sh
R CMD INSTALL .
Rscript inst/examples/demo.R
```

To prepare a source bundle locally, run the following commands from the
directory containing the package source.

```sh
R CMD build .
R CMD check MODtest_1.1.1.tar.gz
```

## Compare groups

Supply one row per observation and one group label per row. The two tests
also accept a `dist` object. At least two observations per group are required.

```r
library(MODtest)

z <- mod_sample(K = 2, n = 60, p = 8, case = 1, seed = 17)
fit <- mod_test(z$x, z$group, B = 9999, seed = 42)
adj <- ca_mod_test(z$x, z$group, seed = 43)

fit
adj
c(MOD = fit$reject, CA_MOD = adj$reject)
```

The default threshold is the empirical median of all unordered distances.
Use `xi = 0.75` for the upper quartile or `tau` for a fixed radius.
The empirical quantile is an order statistic, with all ties included.
A center with all or no neighbors receives score zero.

Both functions return an R test object with `statistic`, `p.value`,
`critical.value`, `reject` and `tau`. For MOD, `B` is the number of Gaussian
draws. Use `reject` for the finite-draw decision, which counts reference
statistics at least as large as the observed value. For CA-MOD,
`calibration = "gumbel"` selects the asymptotic cutoff.
Set `details = TRUE` to inspect the pointwise contrasts and calibration
or adjustment quantities.

## Compare multivariate regression errors

Supply only the slope covariates in `W`. The function adds an intercept
and fits a separate regression for each group. Let $Z=[\mathbf 1,W]$,
let $h_i$ denote the leverage in this fit, and let $r$ be the first
diagonal entry of $(Z^\top Z)^{-1}$. Given the fitted intercept
$\widehat{\alpha}$ and residual $e_i$, each test uses

$$
y_i=\widehat{\alpha}+\sqrt{\frac{1-r}{1-h_i}}\,e_i .
$$

For a regular design this keeps group location differences and preserves
every distance under a common shift. The null theory assumes zero-mean
random covariates or a fixed design with zero column means in each group.
The common intercept is unrestricted. Version 1.1.1 retains the regression
adjustment and weekday distances introduced in 1.1.0. The table and
figure numbers follow manuscript revision 35.

```r
z <- mod_sample(K = 6, n = 180, p = 4, case = 1, setting = "II", seed = 12)
e <- leverage_residuals(z$y, z$group, z$W)
shifted <- leverage_residuals(z$y + 5, z$group, z$W)
stopifnot(max(abs(e + 5 - shifted)) < 1e-10)
mod_test(e, z$group, seed = 13)
ca_mod_test(e, z$group, seed = 14)
```

For comparison, `comparison_tests()` implements EC, GEC and WEC for two
groups, MMCM for even total sample sizes, and GLP for coordinate data.
The same adjusted residual matrix can be passed to all methods. The
comparison tests use their independent-sample reference distributions.

## Study materials

| Task | R function |
| --- | --- |
| List the designs and parameters | `mod_designs()` |
| List the four extended null designs in Table S.10 | `mod_designs("S.10")` |
| Generate one sample | `mod_sample()` |
| Estimate rejection frequencies from new draws | `mod_simulate()` |
| Read the four archived power curves | `kim_curves(plot = FALSE)` |
| Analyze the SSE 50 distances or a new returns panel | `sse50_analysis()` |
| Copy the original programs and compact inputs | `export_replication("study-copy")` |

For compatibility, `mod_designs("S.9")` still returns the extended designs
in Table S.10. To compare CA-MOD cutoffs as in Table S.9, select the null
rows of `mod_designs("II")`.

See [REPLICATION.md](REPLICATION.md) for the table map, command-line
examples, seed conventions, original Python and C++ drivers, and data
availability. Fresh R estimates use a different random-number generator
from the original simulations. The archived CSV summaries preserve the
reported results.

## Authors and terms

Copyright (c) 2026 Wei Lan, Long Feng, Runze Li and Chih-Ling Tsai.
The authors' software is licensed under the [GNU General Public License, version 3](LICENSE).
Third-party material and [data](DATA_SOURCES.md) retain their original terms.
Contact [Long Feng](mailto:flnankai@nankai.edu.cn) for questions about the
software.
