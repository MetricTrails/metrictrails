# metrictrails (development version)

* `get_dem()` and `ele_correction()` read the Copernicus DEM GLO-30, from the Microsoft Planetary Computer, instead of the AWS Terrain Tiles, whose void cells next to water gave elevations of thousands of metres below the sea. Open sea is `NA`. The elevations change with respect to 1.0.0.
* The standard resolution of the DEM is 1 m: `res = 1` is the default of `get_dem()`, in cells of the UTM zone with their edges on whole metres, and `ele_correction()` without a DEM reads the same cells, computing only those under the stream.
* `ele_correction()` without a DEM fits the elevation along the track (`pos_error`, 10 m by default, 0 for none). On a path across a steep hillside, a few metres aside in the position are metres of false climb; the fit gives less weight to the DEM there, and follows it closely where the path goes straight up.
* `get_dem()` gains `smooth`, a Gaussian smoothing of the cells in metres (30 by default, 0 for none). `z` is deprecated and ignored, and `max_tiles` counts files of 1 by 1 degree.
* `read_stream()` also reads TCX, KML, KMZ and FIT files, with the same column names as GPX. No new dependencies.
* `write_stream()` also writes TCX and KML, chosen by the extension of the file, and keeps heart rate, cadence, temperature and power where the format has a place for them. New argument `desc`. Times keep their milliseconds (they were cut to the second), the name is escaped, and other extensions are an error (they were written as GPX).
* `read_stream()` reads the sensors of a KML `gx:Track` written by `write_stream()`.
* `summarise_stream()` gains `sinuosity_local`, the mean ratio between path length and chord over windows of `window` metres (new arguments `window` and `closed_tol`).
* `summarise_stream()`: `sinuosity` is now `NA` for closed paths (first and last readings closer than `closed_tol`); previously it was `Inf` for exact loops and very large for nearly closed ones.
* `citation("metrictrails")` reports the installed version; it said 0.1.0.

# metrictrails 1.0.0

* First CRAN release.
