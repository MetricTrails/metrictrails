# metrictrails (development version)

* `read_stream()` also reads TCX, KML, KMZ and FIT files, with the same column names as GPX. No new dependencies.
* `write_stream()` also writes TCX and KML, chosen by the extension of the file, and keeps heart rate, cadence, temperature and power where the format has a place for them. New argument `desc`. Times keep their milliseconds (they were cut to the second), the name is escaped, and other extensions are an error (they were written as GPX).
* `read_stream()` reads the sensors of a KML `gx:Track` written by `write_stream()`.
* `get_dem()`: a void that a terrain tile does not declare (-32768) is `NA`, and no longer mixes with its neighbours as a spike.
* `summarise_stream()` gains `sinuosity_local`, the mean ratio between path length and chord over windows of `window` metres (new arguments `window` and `closed_tol`).
* `summarise_stream()`: `sinuosity` is now `NA` for closed paths (first and last readings closer than `closed_tol`); previously it was `Inf` for exact loops and very large for nearly closed ones.
* `citation("metrictrails")` reports the installed version; it said 0.1.0.

# metrictrails 1.0.0

* First CRAN release.
