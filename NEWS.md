# metrictrails (development version)

* `get_dem()` and `ele_correction()` read the Copernicus DEM GLO-30, from the Microsoft Planetary Computer, instead of the AWS Terrain Tiles, whose void cells next to water gave elevations of thousands of metres below the sea. Open sea is `NA`. The elevations change with respect to 1.0.0.
* The standard resolution of the DEM is 1 m: `res = 1` is the default of `get_dem()`, in cells of the UTM zone with their edges on whole metres, and `ele_correction()` without a DEM reads the same cells, computing only those under the stream.
* `ele_correction()` without a DEM fits the elevation along the track (`pos_error`, 10 m by default, 0 for none). On a path across a steep hillside, a few metres aside in the position are metres of false climb; the fit gives less weight to the DEM there, and follows it closely where the path goes straight up.
* `get_dem()` gains `smooth`, a Gaussian smoothing of the cells in metres (30 by default, 0 for none). `z` is deprecated and ignored, and `max_tiles` counts files of 1 by 1 degree.
* `read_stream()` also reads TCX, KML, KMZ and FIT files, with the same column names as GPX. No new dependencies.
* `write_stream()` also writes TCX and KML, chosen by the extension of the file, and keeps heart rate, cadence, temperature and power where the format has a place for them. New argument `desc`. Times keep their milliseconds (they were cut to the second), the name is escaped, and other extensions are an error (they were written as GPX).
* `read_stream()` reads the sensors of a KML `gx:Track` written by `write_stream()`.
* `summarise_stream()` no longer loses the climb across readings without elevation, and the first reading of each segment does not count as idle nor in `resolution`.
* `summarise_stream()`: `sinuosity` is now `NA` for closed paths (first and last readings closer than `closed_tol`, a new argument); previously it was `Inf` for exact loops and very large for nearly closed ones.
* `resample_stream()` has a fixed default, `res = 5`, the same for every stream. The default was the resolution of each stream, which brings back the differences between devices when recordings are compared; it is still available as `res = "nyquist"`.
* `resample_stream()` keeps the ends of segments shorter than `res`, which were left out without notice, and the first and last times of each segment, which a stop moved inwards.
* `resample_stream()` keeps the position when the stream has other columns called `x` or `y`; they replaced it.
* `match_stream()` returns `NA` elevation, slope and vertical speed when the reference has no elevation (it was 0), matches a single reading, and `dims = 3` needs `ele` in the reference.
* `read_stream()` and `uniform_stream()` apply the time offsets of GPX files and of text (`+02:00`), which were ignored, and a GPX time without zone is UTC, not local. `uniform_stream()` reads factors by their labels.
* `sanitize_stream()`: a missing time no longer removes positions with the Gaussian kernel, LOESS, the pipeline or `action = "interpolate"`; a time that never increases is ignored with a warning; `"pipeline"` accepts segments shorter than its window; LOESS stops when its span covers fewer than 2 readings, where it displaced them by thousands of kilometres.
* `detect_stream()` finds every lap of a repeated loop. It skipped laps, because a lap ends on the reading where the next one starts and that was taken as an overlap.
* `detect_stream()` gives the right direction when the stream has missing coordinates.
* `match_stream()` refines a reference that is coarse for the interval between readings, where the match fell behind (with a reference every 5 m, by a median of 187 m in the example data, now 6 m). `lon`, `lat`, `ele` and `s_ref` are positions on the reference, and `ref_index` its nearest row. With a fine reference the results are the same, about 8 times faster.
* Readings with impossible coordinates no longer change the UTM zone of the stream, and streams that cross the antimeridian are projected in a zone next to it.
* `write_stream()` leaves out readings without a position, with a warning; in GPX they were read back at latitude or longitude 0.
* `tobler_speed()` refuses more than one set of parameters, `fractal_stream()` refuses divider sizes that are not positive (0 never ended), and empty streams, missing coordinates and unreadable GPX files give clear errors.
* `citation("metrictrails")` reports the installed version; it said 0.1.0.

# metrictrails 1.0.0

* First CRAN release.
