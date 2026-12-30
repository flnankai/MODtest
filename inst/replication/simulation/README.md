> **R distribution.** These notes describe the original study archive. The R package includes all program sources and compact summaries. Checks of historical trials require the .csv.gz files in the full paper archive. Manuscript table checks additionally require the corresponding LaTeX files. For R workflows see REPLICATION.md in the repository.

# Regression experiments in Setting II

Run all commands from the simulation directory. All methods use the same leverage-adjusted residuals in each replication. The two-group comparison uses EC, GEC, WEC, MMCM, GLP, MOD and CA-MOD. The six-group comparison uses MMCM, GLP, MOD and CA-MOD.

## Verify the reported results

Python 3.12, NumPy and SciPy are sufficient for these commands. The table check uses the archived trials. The second command replays selected replications. Neither command requires a compiler.

```sh
python3 -B setting_ii.py --verify
python3 -B check_reg.py
```

The first command checks 80,000 unique trial identifiers and reconstructs both tables. The second independently checks MOD and CA-MOD on the first trial in each of the 64 designs, including the leverages, graph, statistics and Gaussian simulation decisions. To regenerate both summary CSV files from the supplied archive, run `python3 -B setting_ii.py --export`.

- **Setting_II.csv** contains 1,000 replications per design. For two groups the null rows give Table 4 and the other rows give Table S.6. The six-group rows give Table S.7. The CA-MOD and CA-MOD_Gumbel columns in the null rows give Table S.8.
- **Setting_II_highdim.csv** gives the seven rejection frequencies for each design in Table S.9. The 5,000 replications consist of the 1,000 main null samples and 4,000 further independent samples.
- **setting_ii_trials.csv.gz** contains one row per (K, n, p, case, rep). For the 64,000 main trials rep runs from 0 to 999. For the four additional two-group null experiments it runs from 1,000 to 4,999. The fields prefixed with p_ are the competing tests' p-values. Rejection uses p < 0.05. MOD_reject and CA_finite_reject record the main decisions. CA_Gumbel_reject records the limiting-cutoff decision. For the main trials, threshold is on the distance scale, MOD and CA_MOD are the squared maxima, and m is the contrast count. A hit count of −1 marks a decisive bound with fewer than 500 proposals. The additional trials retain the rejection indicators and competing p-values. Blank fields denote quantities outside the reported design or quantities not stored for the additional trials.

## Simulation design

The total sample sizes are 150 and 300 with group sizes n/3 and 2n/3, or 600 and 900 with six groups of size n/6. The response dimension p is 25, 50, 100 or 200. Fit separate regressions by least squares without an intercept, using two independent standard normal covariates and unit coefficients. Divide each fitted residual vector by sqrt(1 − h_ii), where h_ii is the corresponding diagonal entry of the group hat matrix.

Case 0 uses standard multivariate normal errors. Cases 1, 2 and 3 change the second group or the last three groups. Case 1 adds a/√p to each mean coordinate. Case 2 adds b/√p times the all-ones matrix to the identity covariance. Case 3 uses a multivariate t distribution with ν degrees of freedom standardized to identity covariance. The values of (a, b, ν) are (2, 0.8, 45) for two groups and (1.8, 0.75, 30) for six groups.

The data, tie keys, Gaussian calibration and GLP random streams use seeds beginning with 261224052, 261224053, 261224054 and 261224162 respectively, followed by K, n, p, case and rep. Each method regenerates the same design matrix and errors using regression.sample and calls regression.residuals.

## Test implementations

- MOD and CA-MOD use the empirical median of the pooled distances, defined by order statistic ceil(M/2) among M = n(n−1)/2 distances. Each center retains its own variance estimate. MOD uses the estimated Gamma matrix with the decision rule for 9,999 Gaussian draws described below. CA-MOD uses the finite-sample cutoff for the main results and the Gumbel cutoff for the additional size comparison.
- EC, GEC and WEC use 15 successive minimum spanning trees of the pooled Euclidean distances, excluding earlier edges at each stage. When remaining edges cannot span all vertices the algorithm uses the minimum spanning forest. EC uses the lower tail for between-group edges. GEC uses the quadratic form of the two within-group edge counts and the chi-squared reference with two degrees of freedom. WEC uses the upper tail of the standardized within-group count with weights proportional to the opposite sample sizes. See [gTests](https://rdrr.io/cran/gTests/src/R/gTests.r).
- MMCM uses a minimum-total-distance perfect matching. The solver rounds Euclidean costs after scaling by 10 to the power 11 and verifies primal and dual optimality. The squared Mahalanobis statistic for the cross-group counts uses K(K−1)/2 degrees of freedom, including the two-group case. See [Mukherjee et al.](https://arxiv.org/pdf/1906.04776).
- GLP follows the Fisher combination of orders 1–4 in [LPKsample 2.1](https://rdrr.io/cran/LPKsample/src/R/GLP.R), with quadratic kernel offset 0.5. For the even orders it subtracts group coordinate medians if the order-1 p-value falls below 0.05. It retains spectral directions 2 through K. To implement 20 starts, the first uses the group centers in the spectral coordinates when valid. Subsequent starts use distinct randomly selected observations. Empty initial clusters are replaced. The best within-cluster sum of squares among 20 valid Hartigan–Wong runs is retained. Each order uses the Pearson statistic on the group-by-cluster table. Fisher combination uses eight degrees of freedom.

These implementations use Python and C++. They do not call R. Small numerical differences in the linear algebra and k-means solutions can affect individual replications across platforms.

## Reproduce the trials

The production environment used Linux, NumPy 2.3.5, SciPy 1.17.0 and GCC 14.2. Work in a fresh copy to preserve the supplied archive. The following commands compile the routines, repeat a sample of 68 trials, and then regenerate all 80,000 trials and the two summaries. The worker count is optional.

```sh
bash build.sh
python3 -B setting_ii.py --replay --workers 4
CA_ARCHIVE=1 python3 -B setting_ii.py --run --workers 4
```

On x86-64 Linux with a SciPy wheel exporting scipy_cblas_dsyrk, use `bash build.sh --optimized` for the production acceleration. At n = 900, except the first 25 replications of Cases 0 and 1 with p = 25, this removes the known first spectral direction before obtaining the remaining five. The default build uses the general eigensolver for all designs. Both solve the same spectral problem. The command `--run` replaces the trial file and both CSV summaries upon successful completion.

# Direct K-sample experiments

Run the commands below in this directory. The archived data cover Tables 1–3, Tables S.1–S.5, the contamination experiment and the MOD and CA-MOD curves in the comparison with Kim (2021). The comparison methods retain the original results. The Kim curves in plot.py retain the ordinates of the submitted vector figure.

The experiments use 1,000 repetitions per setting and a nominal level of 0.05. The 215 settings comprise 192 cells with three distance quantiles, six low-dimensional null cells, eight contamination cells and nine additional curve points. A single null cell supplies the first point of each curve and the standard alternatives also occur in the tables. The median is the empirical inverse cdf at 0.5. All graphs use the lower triangle of the pooled distances and order statistic ceil(xi*n*(n-1)/2). Ties at the threshold are included.

## Quick verification

Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and ReportLab 4.4.10 were used. ReportLab is only needed to generate the plot. Work in a copy if you wish to keep the original output files.

```sh
python -m pip install numpy scipy reportlab
python check_ca.py
python compare.py
python plot.py --figure
```

check_ca.py enumerates small fixed-size group allocations to check the aggregate variances, constructs the dense linear map independently, compares the graph at each selected sample quantile, and checks 42 archived trials. compare.py matches the two archives by design and repetition, checks the number of constant rows, recomputes both CA-MOD rejection decisions from each statistic and checks all the aggregate counts. It produces JBES_MOD_CA_MOD_v9.csv. plot.py writes KIM9.pdf locally.

## Full CA-MOD run

```sh
CA_ARCHIVE=1 python ca_mod.py all 8
python ca_export.py
python compare.py
```

The last argument is the number of worker processes. The NumPy implementation needs no compiler. An optional speedup for the row norms can be built before running the scripts on Linux with the following command.

```sh
gcc -O3 -ffast-math -fPIC -shared -o helmert.so helmert.c -lm
```

Setting CA_PYTHON=1 selects the NumPy path even when the shared object is present. The two implementations agree to numerical precision. ca_mod.py stores batches in ca_runs. Existing completed batches are reused, so use a fresh directory when changing the design. The default threshold is the median. Both finite and limiting critical values are evaluated on exactly the same statistic.

## CA-MOD aggregate calculations and validation

The default score function uses a symmetric eigensolver for the two largest algebraic eigenvalues of the centered adjacency matrix. For a numerical tie it uses the entire leading eigenspace. It normalizes the projection of the pooled mean squared distances, with the independent tie breakers as a fallback if that projection vanishes. The projection rule is invariant to the choice of an orthonormal basis of the eigenspace. After rescaling each nonzero aggregate weight vector by its largest absolute entry, the routine evaluates the residual Frobenius norm directly if subtraction would lose precision. The tolerance for identifying numerical zeros is based on 64 times the matrix order times machine precision. These computations apply to the direct tests and the tests on leverage-adjusted residuals. The optional C routine only computes the local row norms.

The archived trials used an iterative largest-eigenvalue solver with tolerance 1e-6 and treated aggregate variances up to 1e-14 as zero. The full-run commands above select those original numerical conventions via CA_ARCHIVE=1. Omit that prefix to use the reference computation. Clear the ca_runs directory or start from a fresh copy when switching solvers. Individual statistics can differ slightly across numerical libraries.

The following command compares the reference solver with the stored decisions and tests the projection rule on graphs with repeated leading eigenvalues. It also verifies the two SSE 50 statistics when the empirical directory is present.

```sh
python -B check_spectrum.py 4
```

The archive contains 215,000 direct statistics and 64,000 regression statistics. In the original archive the 16,000 additional high-dimensional regression records store decisions only. The separate file `../audit/S9_replay.csv.gz` now gives the statistics and calibration records for all 20,000 Table S.9 trials, including those 16,000. Run `python3 -B ../audit/replay_highdim.py 2` from this directory for a fresh reconstruction. The remainder of this paragraph describes the spectrum checks against the original archive. For each stored statistic the script checks the rejection indicators against both critical values. It then reconstructs the first trial of each of the 215 direct and 64 regression designs, the first additional trial in each of four high-dimensional designs, and all 258 records whose statistic lies within 0.01 of either cutoff. Both decisions agree for all 541 reconstructed trials. The maximum absolute differences in the statistic were below 0.000018 (direct) and 0.000010 (regression) among the reconstructed trials with stored statistics. The archive retains the original trial values.

## MOD with the estimated Gamma matrix

The paired MOD results are retained from the preceding Gamma-based runs. To regenerate their archives in a fresh copy, run

```sh
python mod_size.py all 8
python mod_power.py all 8
python mod_export.py
python compare.py
```

The drivers are set up for the two-group and six-group designs of the article. For K=2 the groups have sizes n/3 and 2n/3. For K=6 each group has size n/6. The calibration uses 9,999 Gaussian maxima. The decision is known once the number of exceedances reaches 500. In the extreme upper tail, mod_power.py uses an equivalent binomial calculation. With m active rows, cutoff t on the absolute scale, and marginal tail p, the union bound is m*p. For m*p at most 0.14, draw the number of proposals from a binomial distribution with parameters 9,999 and m*p. Select a coordinate uniformly, draw the Gaussian vector given its positive exceedance, and retain the proposal with probability 1 divided by the number of absolute exceedances. Symmetry accounts for both signs. This gives the same exceedance-count distribution as the direct draws. The scripts fix separate seeds for data, Gaussian draws and tie breakers.

## Reading the files

- JBES_MOD_CA_MOD_v9.csv gives the paired rejection rates and counts. MOD_Gamma and CA_MOD_finite are the primary columns. CA_MOD_Gumbel is a diagnostic. The manuscript reports the limiting calibration only for median null settings.
- The case codes are 0 for the null, 1 for the mean shift, 2 for the covariance shift, 3 for the standardized multivariate t distribution and 4 for contamination. The parameter is the shift numerator before division by the square root of p in Cases 1 and 2, the degrees of freedom in Case 3, and the contamination probability in Case 4.
- CA_MOD_v9.csv contains the full set of CA-MOD rates. CA_Kim_v9.csv and MOD_Kim_Gamma.csv contain the plotting coordinates. The infinity entry denotes the Gaussian null.
- CA_trials_v9.csv.gz uses zero-based repetitions. The statistic is the maximum squared adjusted coordinate. The contrasts column contains m_n. The MOD files replications.csv.gz and power_replications.csv.gz use one-based repetitions. Matched observations and thresholds use the same simulation seeds. The counts in the two archives include any constant rows, whose original score is set to zero.

