# Replication guide

Run `R CMD INSTALL .` in the repository root first. The commands below use
the installed package. The repository also includes a command-line driver,
`scripts/reproduce.R`. Use a **new output directory** for each command.

## Choose the output

| Goal | Command from the repository root |
| --- | --- |
| Check the installation on synthetic data | `Rscript scripts/reproduce.R demo` |
| Inspect grid rows and manuscript replication counts | `Rscript scripts/reproduce.R grids grids` |
| Copy the Python drivers, comparison code, CSV summaries and distances | `Rscript scripts/reproduce.R export study-copy` |
| Recover the four archived power curves as a CSV and PDF | `Rscript scripts/reproduce.R curves archived-curves` |
| Generate a short new run for the first regression design | `Rscript scripts/reproduce.R run pilot II 2 99 17 default 1` |
| Analyze the archived weekday distances using the study's draw count | `Rscript scripts/reproduce.R sse50 weekdays 5000000` |

The demo uses synthetic data only. The grids and curves commands draw no
new samples. The `run` and `sse50` commands perform new calculations.
The full simulation grids and the five-million-draw analysis can take
considerable time. Use a small run first.

## Table and file map

Paths below are relative to the writable directory made by
`export_replication("study-copy")` or the `export` command.

| Study component | Input or summary | R entry point |
| --- | --- | --- |
| Sections 4.1 and 4.2, Tables 1–3 and S.2–S.6, and contamination experiment | `simulation/JBES_MOD_CA_MOD_v9.csv` | `mod_designs("I")` |
| Section 4.3, Table 4 and Tables S.7–S.9 | `simulation/Setting_II.csv` | `mod_designs("II")` |
| Extended null experiment, Table S.10 | `simulation/Setting_II_highdim.csv` | `mod_designs("S.10")` |
| Figure S.2 | `simulation/MOD_Kim_Gamma.csv`, `simulation/CA_Kim_v9.csv`, `simulation/plot.py` | `kim_curves()` |
| Section S.1, Table S.1 and Figure S.1 | `empirical/output/summary.csv`, `empirical/distances.npz` | `sse50_analysis(plot = TRUE)` |

In revision 35, Section S.2 reports the supplementary simulations and
Section S.3 describes the competing methods. The identifier `S.5` in
the direct-comparison CSV still denotes the low-dimensional designs,
now reported in Table S.6. We retain the original identifiers for
comparison with earlier archives.

Table S.9 compares the two CA-MOD calibrations on the rows with
`case == 0` in `mod_designs("II")`. For compatibility, the old argument
`"S.9"` still selects the four extended designs now in Table S.10.
The `grids` command writes these designs to `S.10.csv`.

The `sse50` and `curves` commands write `SSE50_Weekdays_v35.pdf`
(Figure S.1) and `JBES_MOD_Kim_Power_v35.pdf` (Figure S.2), respectively.
The Python plotting scripts use the same filenames.

The direct-comparison CSV contains MOD and CA-MOD. The two Kim kernel
series are archived ordinates from the original figure. Their underlying
trial records are unavailable. The `Kim` grid generates new neighborhood
test curves at the same signal strengths. In the regression tables,
each method uses the same adjusted observations for each trial.

The compact package includes summary files and the programs for new runs.
The full paper archive also contains the larger trial logs. Commands that
verify or replay individual trials require those logs or a completed run
in the corresponding directory.

## New simulations in R

```r
library(MODtest)
grid <- mod_designs("II")
pilot <- mod_simulate(grid[1:2, ], reps = 2, B = 99, seed = 17, keep = TRUE)
pilot$rates
pilot$trials
```

Run an individual design or a complete grid from the shell as follows.

```text
Rscript scripts/reproduce.R run DIR SETTING [REPS] [B] [SEED] [METHODS] [ROW]
```

- `SETTING` accepts `I`, `II`, `Kim`, `S.10` and `all`. The combined grid
  contains 215 direct and 64 regression designs. The curve locations and
  extended null designs reuse rows of these grids.
- `REPS` defaults to one. Use `paper` for the counts in the grid, or
  `reps = NULL` in R. The main designs use 1,000 replications. Each
  extended design uses 5,000, including the first 1,000 from Setting II.
- `B` defaults to 9,999 Gaussian maxima and `SEED` defaults to 1.
  The command-line significance level is 0.05. Use the R interface to
  choose another level.
- `METHODS` defaults to `default`, which selects MOD and both CA-MOD
  calibrations. Use `all` for all applicable tests or give a comma-separated
  list such as `MOD,CA-MOD,GLP`. For six groups the three two-group
  edge-count methods are omitted.
- `ROW` defaults to `all`. Select one row by its one-based index from
  the corresponding grid. Each output directory contains the selected
  grid, trial CSVs, a running `rates.csv` and the R session information.
  The grid's `reps` column describes the paper design. The counts in
  `rates.csv` reflect the actual run.

Full R runs, with a separate directory per grid, can be started with

```sh
Rscript scripts/reproduce.R run direct I paper 9999 1 default
Rscript scripts/reproduce.R run regression II paper 9999 1 all
Rscript scripts/reproduce.R run extended S.10 paper 9999 1 all
Rscript scripts/reproduce.R run new-curves Kim paper 9999 1 default
```

Setting I uses the observations directly. Setting II fits a separate
regression with an intercept and two slope covariates in each group.
Every method uses the adjusted observations from `leverage_residuals()`.
The intercept is estimated even under the standard Gaussian null, where
its population value is zero. The mean shift in Case 1 remains in the
adjusted observations.
Cases 1–3 change the mean, covariance or standardized multivariate Student
distribution in the second group or last three groups. Case 4 introduces
contamination in the two-group direct experiment. See `?mod_designs` for
the parameter definitions.

Within R, the sample seed depends on the design and replication. Different
quantile levels share the same observations. Changing the selected methods
preserves the sample stream. Use the same seed for the extended and main
regression grids to retain the overlap. R and NumPy generate different
random sequences. Eigenvalue solvers, matching ties and clustering starts
can also change individual outcomes.

## Weekday analysis

The archive supplies the two vectors of Euclidean distances among the 243
trading days of 2020, with dates, weekdays, leverages and intercept
variance factors. The 50 stocks
are the constituents on December 31, 2019. Four missing returns were
filled with zero before fitting weekday-specific regressions on the
CSI 300 return. Each regression includes an intercept. We adjust the
fitted residuals and add the estimated weekday intercept. The two
analyses use separate median distances.

```r
library(MODtest)
fit <- sse50_analysis(B = 9999, plot = TRUE)
fit$summary
head(fit$days)
```

The exported `empirical/output` directory includes the archived summary,
`raw.json`, `adjusted.json`, `raw_days.csv`, `adjusted_days.csv` and
`treatment.csv`. These files allow the Python figure to be rebuilt without
drawing new reference statistics. The constituent codes are listed in
`empirical/sse50_20191231.txt`. The market-value file `stocks.csv` is
excluded from the GitHub distribution.

The study used 5,000,000 Gaussian maxima for each MOD calculation.
The R command-line runner records both sets of test objects, daily
neighborhood statistics, a summary and a two-panel PDF. The plotted
diamonds identify the dates with a zero replacement. The archived Python
results are as follows. The R tests use the same observed statistics
and an independent Gaussian simulation for the MOD p-values.

| Data | Median distance | MOD | MOD p | CA-MOD | CA-MOD p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Raw returns | 19.4490 | 9.7487 | 0.2304 | 8.7488 | 0.4590 |
| Adjusted observations | 16.6473 | 12.8408 | 0.0587 | 8.5443 | 0.4971 |

For a new panel, call
`sse50_analysis(returns = X, market = market, dates = dates)`.
Use one row per date, with the market vector in the same order.
The original WIND workbook is unavailable in this distribution.
The export includes the constituent list, two supplementary return
series and source notes in `empirical/README.md`.

## Original Python and C++ workflow

Make a fresh export before regenerating results. Some drivers write
over summary files or resume previously created batches. The original
workflow used Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The plotting
scripts also require Matplotlib and ReportLab.

```sh
Rscript scripts/reproduce.R export python-run
cd python-run
python3 -m pip install numpy scipy matplotlib reportlab
python3 -B empirical/compute.py --draws 5000000
python3 -B empirical/figure.py
```

To redraw the figure from archived daily results, skip `compute.py` and
run `figure.py` in a fresh export. To rebuild distances from
a compatible original workbook, run
`python3 -B empirical/prepare.py "/path/to/workbook.xlsx"` before
`compute.py`. This step requires the original two-sheet layout.

From `python-run/simulation`, the direct comparison can be regenerated
with the following commands. The final argument `4` is the worker count.

```sh
python3 -B mod_size.py all 4
python3 -B mod_power.py all 4
python3 -B mod_export.py
CA_ARCHIVE=1 python3 -B ca_mod.py all 4
python3 -B ca_export.py
python3 -B compare.py
python3 -B plot.py --figure
```

The direct driver has a pure NumPy/SciPy path. A compiled C helper can
accelerate the Helmert calculation. The full Python regression workflow
requires Bash, GCC and a C++17 compiler on Linux. In the same simulation
directory run

```sh
bash build.sh
CA_ARCHIVE=1 python3 -B setting_ii.py --run --workers 4
```

The build also compiles the direct helper. The optional
`bash build.sh --optimized` assumes the original x86-64 Linux environment
and a compatible SciPy OpenBLAS wheel. The `CA_ARCHIVE=1` option selects
the original numerical conventions. Omitting it uses the reference
eigenspace projection. Use separate working directories when comparing
solvers. See `simulation/README.md` in the export for the implementation
details and original seed sequences.
