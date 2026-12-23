# metrictrails (development version)

* `read_stream()` also reads TCX, KML, KMZ and FIT files, with the same column names as GPX. No new dependencies.
* `summarise_stream()` gains `sinuosity_local`, the mean ratio between path length and chord over windows of `window` metres (new arguments `window` and `closed_tol`).
* `summarise_stream()`: `sinuosity` is now `NA` for closed paths (first and last readings closer than `closed_tol`); previously it was `Inf` for exact loops and very large for nearly closed ones.
* `get_dem()`: the voids that a terrain tile does not declare (-32768), and the cells next to water that hold a mix of a void and terrain, are `NA`; they gave spikes of hundreds or thousands of metres. A cell is dropped below -500 m, or when it falls from a neighbouring cell more steeply than terrain does (10 m per metre of cell below sea level, 60 above it).
* `citation("metrictrails")` reports the installed version; it said 0.1.0.

# metrictrails 1.0.0

* First CRAN release.
