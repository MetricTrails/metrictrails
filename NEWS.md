# metrictrails (development version)

* `read_stream()` also reads TCX, KML, KMZ and FIT files, with the same column names as GPX. No new dependencies.
* `summarise_stream()` gains `sinuosity_local`, the mean ratio between path length and chord over windows of `window` metres (new arguments `window` and `closed_tol`).
* `summarise_stream()`: `sinuosity` is now `NA` for closed paths (first and last readings closer than `closed_tol`); previously it was `Inf` for exact loops and very large for nearly closed ones.
* `get_dem()`: a void that a terrain tile does not declare (-32768) is `NA`, and no longer mixes with its neighbours as a spike.
* `citation("metrictrails")` reports the installed version; it said 0.1.0.

# metrictrails 1.0.0

* First CRAN release.
