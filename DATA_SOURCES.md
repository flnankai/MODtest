# Data and provenance

The tests accept user-provided numeric matrices or Euclidean distance objects. The simulation functions generate their inputs. The package installs without downloading data.

## SSE 50 application

The study fixes membership on 31 December 2019. The application uses 243 trading days from 2020. Four missing stock returns were coded as zero before the weekday regressions. In the second analysis we fit a separate regression on the CSI 300 return with an intercept for each stock and weekday. We scale the residual by the square root of the ratio of one minus the intercept variance factor to one minus its leverage, then add the fitted intercept.

- `inst/extdata/distances.npz` holds two condensed distance arrays, calendar information, leverages from the augmented designs, five intercept variance factors and auxiliary summaries. The original WIND workbook and individual stock panel are excluded. The arrays support distance-based analyses. They cannot be used to refit an arbitrary regression.
- `inst/replication/empirical/` contains the constituent codes, two supplemental public return series, the scripts and the application summaries. See its [source notes](inst/replication/empirical/README.md) for the exchange records and the archived series for 600837.SH and 601989.SH. Those two series came from public archives.
- `export_replication()` places the distance file next to the application scripts in the destination directory. The plot can be generated from the included daily summaries and missing-date record.
- To fit from raw observations, supply your own return matrix, dates and market series to `sse50_analysis()`. The separate Python data-preparation script expects the original workbook layout. Access to that workbook must be obtained independently.

## Simulation records

The compact CSV summaries under `inst/replication/simulation/` are archived outputs. The KIMG and KIME series are historical values in the original plotting program. The GitHub source omits trial-level archives and manuscript files. See [REPLICATION.md](REPLICATION.md) for fresh runs and a map of the archived outputs.

Third-party data retain the terms of their providers. No rights in the underlying commercial database are conveyed.
