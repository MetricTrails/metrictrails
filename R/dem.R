#' Download a Digital Elevation Model for a stream
#'
#' @description
#' Reads the Copernicus DEM GLO-30 around the stream: a global surface model with
#' cells of about 30 m, free and without void cells next to water. Only the part
#' under the stream, with a margin of `buffer` metres, is read, from the copy of
#' the original files in the Microsoft Planetary Computer; no account is needed.
#' Cells without data (open sea) are `NA`.
#'
#' The cells carry an error of their own, which adds climb that is not there when a
#' stream crosses many of them on flat ground. `smooth` replaces every cell by the
#' mean of its neighbours, weighted with a Gaussian of that standard deviation in
#' metres. Against sports watches, over 586 activities of 70 people, 30 m took the
#' median ratio of elevation gain from 1.88 to 0.97 on flat ground and from 1.11 to
#' 1.06 on hills.
#'
#' The DEM is then refined, with bilinear interpolation, to the standard
#' resolution: cells of 1 m in the UTM zone of the stream, with their edges on whole
#' metres, so that a place is always in the same cell. Refining brings the elevation
#' gain close to that of a lidar DEM (Sanchez et al., 2024). A large area has many
#' cells of 1 m; [ele_correction()] computes only those under the stream.
#'
#' @param data A stream with `lon` and `lat`.
#' @param z Deprecated and ignored: the zoom level of the Terrain Tiles, the
#'   source up to version 1.0.0.
#' @param res Resolution in metres, 1 by default. `NULL` keeps about that of the
#'   original cells.
#' @param method Resampling method: see [resample_dem()].
#' @param buffer Width (m) of the margin around the stream.
#' @param max_tiles Optional maximum number of files of 1 by 1 degree to read
#'   (`Inf` by default).
#' @param smooth Standard deviation (m) of the Gaussian smoothing. 0 keeps the
#'   original cells.
#'
#' @return A `terra::SpatRaster` in the UTM zone of the stream.
#'
#' @references
#' Sanchez, R., Egli, P., Besomi, M., & Truffello, R. (2024). Assessing the
#' impact of Digital Elevation Model resolution on elevation gain estimations
#' in trail running. *2024 International Conference on Electrical, Computer
#' and Energy Technologies (ICECET)*. \doi{10.1109/ICECET61485.2024.10698606}
#'
#' Copernicus DEM GLO-30: \doi{10.5270/ESA-c5d3d65}. Contains modified Copernicus
#' data, (c) DLR e.V. 2010-2014 and (c) Airbus Defence and Space GmbH 2014-2018,
#' provided under COPERNICUS by the European Union and ESA; all rights reserved.
#'
#' @export
#'
#' @examples
#' \donttest{
#' f = system.file("extdata", "gpx_route.gpx", package = "metrictrails")
#' # needs internet: without it, only the message is shown
#' dem = try(get_dem(read_stream(f)))
#' dem
#' }
get_dem = function(data, z = NULL, res = 1, method = "bilinear", buffer = 500, max_tiles = Inf, smooth = 30) {
  check_columns(data, c("lon", "lat"), "get_dem")
  if (!is.null(z)) {
    warning("'z' is ignored: the DEM is no longer read from the Terrain Tiles.", call. = FALSE)
  }
  epsg = utm_epsg(data$lon, data$lat)
  if (diff(range(data$lon, na.rm = TRUE)) > 180) {
    stop("get_dem() cannot cover both sides of the antimeridian; use ele_correction() without 'dem'.", call. = FALSE)
  }
  crs = paste0("EPSG:", epsg)
  xy = to_metric(data$lon, data$lat, epsg)
  box = c(min(xy[, 1], na.rm = TRUE) - buffer, max(xy[, 1], na.rm = TRUE) + buffer,
          min(xy[, 2], na.rm = TRUE) - buffer, max(xy[, 2], na.rm = TRUE) + buffer)
  dem = copernicus_dem(data, buffer, max_tiles, smooth)
  if (!is.null(res) && method %in% c("bilinear", "near")) {
    box = c(floor(box[1] / res), ceiling(box[2] / res), floor(box[3] / res), ceiling(box[4] / res)) * res
    dem = terra::project(dem, terra::rast(terra::ext(box), resolution = res, crs = crs), method = method)
  } else {
    dem = terra::crop(terra::project(dem, crs, method = "bilinear"), terra::ext(box))
    if (!is.null(res)) {
      dem = resample_dem(dem, res, method = method)
    }
  }
  names(dem) = "ele"
  dem
}

# The Copernicus DEM around a stream, smoothed, on its own grid (EPSG:4326). The
# files hold 1 by 1 degree: 3600 rows and, by latitude, 3600 to 360 columns; the
# centre of their first cell is their north-west corner. Where a stream crosses
# files of different width, all take the finest one.
copernicus_dem = function(data, buffer = 500, max_tiles = Inf, smooth = 30, read = read_copernicus) {
  ok = !is.na(data$lon) & !is.na(data$lat)
  lon = data$lon[ok]
  lat = data$lat[ok]
  margin = buffer + 3 * smooth + 70 # 70 m: the two cells of the interpolation
  dlat = margin / 110574
  dlon = margin / (111320 * cos(min(max(abs(lat)) + dlat, 89) * pi / 180))
  corners = expand.grid(x = c(-1, 0, 1), y = c(-1, 0, 1))
  tiles = NULL
  for (k in seq_len(nrow(corners))) {
    tiles = unique(rbind(tiles, cbind(ceiling(lat + corners$y[k] * dlat) - 1, floor(lon + corners$x[k] * dlon))))
  }
  tiles = tiles[order(-tiles[, 1], tiles[, 2]), , drop = FALSE]
  if (nrow(tiles) > max_tiles) {
    stop(nrow(tiles), " tiles needed, more than 'max_tiles'.", call. = FALSE)
  }

  # the part of every file under the stream
  parts = list()
  for (k in seq_len(nrow(tiles))) {
    south = tiles[k, 1]
    west = tiles[k, 2]
    near = lat + dlat > south & lat - dlat <= south + 1 & lon + dlon >= west & lon - dlon < west + 1
    if (!any(near)) next
    rows = c(max(floor((south + 1 - max(lat[near]) - dlat) * 3600), 0),
             min(ceiling((south + 1 - min(lat[near]) + dlat) * 3600), 3599))
    cols = c(max(min(lon[near]) - dlon - west, 0), min(max(lon[near]) + dlon - west, 1))
    part = read(south, west, rows, cols)
    if (!is.null(part)) parts[[length(parts) + 1]] = c(part, list(south = south, west = west, row0 = rows[1]))
  }
  n = if (length(parts)) max(vapply(parts, function(p) p$width, 1)) else 3600
  r0 = floor((90 - max(lat) - dlat) * 3600)
  r1 = ceiling((90 - min(lat) + dlat) * 3600)
  c0 = floor((min(lon) - dlon) * n)
  c1 = ceiling((max(lon) + dlon) * n)
  dem = matrix(NA_real_, r1 - r0 + 1, c1 - c0 + 1)
  for (p in parts) {
    rows = (89 - p$south) * 3600 + p$row0 + seq_len(nrow(p$values)) - 1
    cols = max(c0, p$west * n):min(c1, p$west * n + n - 1)
    x = (cols - p$west * n) * p$width / n - p$col0
    keep = x >= 0 & x <= ncol(p$values) - 1
    cols = cols[keep]
    x = x[keep]
    j = floor(x)
    f = rep(x - j, each = nrow(p$values))
    v = (1 - f) * p$values[, j + 1, drop = FALSE] + f * p$values[, pmin(j + 2, ncol(p$values)), drop = FALSE]
    inside = rows >= r0 & rows <= r1
    dem[rows[inside] - r0 + 1, cols - c0 + 1] = v[inside, , drop = FALSE]
  }
  if (smooth > 0) {
    phi = (floor((max(lat) + min(lat)) * 2) + 0.5) / 4 * pi / 180 # of the quarter of a degree: the same for any stream there
    dem = gaussian_dem(dem, smooth / ((111132.92 - 559.82 * cos(2 * phi) + 1.175 * cos(4 * phi)) / 3600),
                       smooth / ((111412.84 * cos(phi) - 93.5 * cos(3 * phi)) / n))
  }
  dem = terra::rast(dem, crs = "EPSG:4326",
                    extent = terra::ext((c0 - 0.5) / n, (c1 + 0.5) / n, 90 - (r1 + 0.5) / 3600, 90 - (r0 - 0.5) / 3600))
  names(dem) = "ele"
  dem
}

# Gaussian mean of every cell and its neighbours, up to 3 standard deviations
# (`rows`, `cols`: in cells). Missing cells have no weight and stay missing.
gaussian_dem = function(dem, rows, cols) {
  along = function(m, s) {
    r = ceiling(3 * s)
    w = exp(-(-r:r)^2 / (2 * s^2))
    pad = matrix(0, r, ncol(m))
    unname(as.matrix(stats::filter(rbind(pad, m, pad), w)))[r + seq_len(nrow(m)), , drop = FALSE]
  }
  both = function(m) t(along(t(along(m, rows)), cols))
  ok = !is.na(dem)
  out = both(ifelse(ok, dem, 0)) / both(ok * 1)
  out[!ok] = NA
  out
}

# Elevation at lon/lat from the standard grid, cells of 1 m in UTM with their edges on
# whole metres, refined from `dem` (EPSG:4326). Only the cells used are computed.
extract_1m = function(dem, lon, lat, extract) {
  epsg = utm_epsg(lon, lat)
  xy = to_metric(lon, lat, epsg)
  cell = function(x, y) terra::extract(dem, to_lonlat(x, y, epsg), method = "bilinear")[, 1]
  if (extract == "simple") {
    return(cell(floor(xy[, 1]) + 0.5, floor(xy[, 2]) + 0.5))
  }
  x = floor(xy[, 1] - 0.5) + 0.5
  y = floor(xy[, 2] - 0.5) + 0.5
  f = xy[, 1] - x
  g = xy[, 2] - y
  ((1 - f) * cell(x, y) + f * cell(x + 1, y)) * (1 - g) + ((1 - f) * cell(x, y + 1) + f * cell(x + 1, y + 1)) * g
}

# Slope of the ground (rise over run) to the east and to the north, over two cells.
slope_dem = function(dem, lon, lat) {
  dx = terra::xres(dem)
  dy = terra::yres(dem)
  at = function(x, y) terra::extract(dem, cbind(x, y), method = "bilinear")[, 1]
  cbind((at(lon + dx, lat) - at(lon - dx, lat)) / (2 * dx * 111320 * cos(lat * pi / 180)),
        (at(lon, lat + dy) - at(lon, lat - dy)) / (2 * dy * 111132))
}

# Elevation fitted along the track: the smoothest profile that agrees with the DEM
# within its error. That error is 0.3 m on the flat, and grows with the slope across the
# track, where a few metres aside (`pos_error`) is another elevation. Climbing straight
# up, the slope across is zero and the DEM is followed closely.
fit_track = function(lon, lat, ele, slope, segment, pos_error) {
  kx = 111320 * cos(lat * pi / 180)
  for (rows in split(seq_along(lon), segment)) {
    rows = rows[!is.na(lon[rows]) & !is.na(lat[rows])]
    n = length(rows)
    if (n < 4) next
    dx = diff(lon[rows]) * kx[rows[-1]]
    dy = diff(lat[rows]) * 111132
    s = c(0, cumsum(sqrt(dx^2 + dy^2)))

    # the slope across the track, from its direction over the 15 m before and after
    # (apart, so that turning back does not cancel them)
    across = chord = 0
    for (side in list(pmax(findInterval(s - 15, s), 1), pmin(findInterval(s + 15, s, left.open = TRUE) + 1, n))) {
      dx = (lon[rows[side]] - lon[rows]) * kx[rows]
      dy = (lat[rows[side]] - lat[rows]) * 111132
      across = across + abs(dx * slope[rows, 2] - dy * slope[rows, 1])
      chord = chord + sqrt(dx^2 + dy^2)
    }
    across = ifelse(chord < 1, sqrt(slope[rows, 1]^2 + slope[rows, 2]^2), across / pmax(chord, 1))
    across[is.na(across)] = 0

    # readings closer than half a metre are one knot
    knot = integer(n)
    k = 1L
    last = 0
    for (i in seq_len(n)) {
      if (s[i] - last >= 0.5) {
        k = k + 1L
        last = s[i]
      }
      knot[i] = k
    }
    ok = !is.na(ele[rows])
    first = !duplicated(knot)
    if (sum(first & ok) < 4) next
    z = ifelse(ok, ele[rows], 0)[first]
    h = diff(s[first])
    length_of = pmin((c(h[1], h) + c(h, h[k - 1])) / 2, 30)
    w = ifelse(ok, length_of[knot] / 10 / ((across * pos_error)^2 + 0.3^2), 0)[first]
    ele[rows] = ifelse(ok, smooth_profile(z, w, h, 3000)[knot], NA)
  }
  ele
}

# The profile that minimises sum(w * (z - y)^2) + lambda * (integral of the squared
# second derivative), at knots `h` metres apart: a system of five diagonals.
smooth_profile = function(y, w, h, lambda) {
  n = length(y)
  a = w # the diagonal, and the first and second ones above it
  b = numeric(n)
  d = numeric(n)
  for (i in 2:(n - 1)) {
    p = 1 / h[i - 1]
    q = 1 / h[i]
    m = -(p + q)
    l = lambda * 2 / (h[i - 1] + h[i])
    a[i - 1] = a[i - 1] + l * p * p
    a[i] = a[i] + l * m * m
    a[i + 1] = a[i + 1] + l * q * q
    b[i - 1] = b[i - 1] + l * p * m
    b[i] = b[i] + l * m * q
    d[i - 1] = d[i - 1] + l * p * q
  }
  z = w * y
  for (i in 1:n) { # LDL' factors, in place
    if (i > 1) {
      a[i] = a[i] - b[i - 1]^2 * a[i - 1]
      z[i] = z[i] - b[i - 1] * z[i - 1]
      b[i] = b[i] - b[i - 1] * d[i - 1] * a[i - 1]
    }
    if (i > 2) {
      a[i] = a[i] - d[i - 2]^2 * a[i - 2]
      z[i] = z[i] - d[i - 2] * z[i - 2]
    }
    b[i] = b[i] / a[i]
    d[i] = d[i] / a[i]
  }
  z = z / a
  for (i in (n - 1):1) {
    z[i] = z[i] - b[i] * z[i + 1] - (if (i < n - 1) d[i] * z[i + 2] else 0)
  }
  z
}

# Rows `rows` (from 0) and the fraction `cols` of the columns of a file:
# list(values, width, col0), or NULL for a file that does not exist (sea).
read_copernicus = function(south, west, rows, cols) {
  west = (west + 180) %% 360 - 180
  name = sprintf("Copernicus_DSM_COG_10_%s%02d_00_%s%03d_00_DEM", if (south < 0) "S" else "N", abs(south),
                 if (west < 0) "W" else "E", abs(west))
  old = terra::getGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN")
  terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
  on.exit(terra::setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", old))
  for (attempt in 1:3) {
    part = tryCatch({
      url = paste0("https://elevationeuwest.blob.core.windows.net/copernicus-dem/COP30_hh/", name, ".tif?", copernicus_token())
      status = attr(curlGetHeaders(url), "status")
      if (status == 404) return(NULL)
      if (status != 200) stop("status ", status)
      tile = terra::rast(paste0("/vsicurl/", url))
      width = terra::ncol(tile)
      col0 = min(floor(cols[1] * width), width - 1)
      col1 = min(ceiling(cols[2] * width), width - 1)
      terra::readStart(tile)
      v = terra::readValues(tile, row = rows[1] + 1, nrows = diff(rows) + 1, col = col0 + 1, ncols = col1 - col0 + 1)
      terra::readStop(tile)
      list(values = matrix(v, diff(rows) + 1, byrow = TRUE), width = width, col0 = col0)
    }, error = function(e) e)
    if (!inherits(part, "error")) return(part)
  }
  stop("Could not read the Copernicus DEM (", name, "): ", conditionMessage(part), call. = FALSE)
}

# The anonymous pass of the Planetary Computer, good for some 45 minutes
copernicus_pass = new.env(parent = emptyenv())
copernicus_token = function() {
  if (is.null(copernicus_pass$token) || difftime(Sys.time(), copernicus_pass$time, units = "mins") > 30) {
    text = paste(readLines("https://planetarycomputer.microsoft.com/api/sas/v1/token/cop-dem-glo-30", warn = FALSE), collapse = "")
    copernicus_pass$token = gsub("\\u0026", "&", sub('.*"token" *: *"([^"]+)".*', "\\1", text), fixed = TRUE)
    copernicus_pass$time = Sys.time()
  }
  copernicus_pass$token
}

#' Change the resolution of a DEM
#'
#' @description
#' Refines or coarsens a Digital Elevation Model.
#'
#' * `"bilinear"` and `"near"` resample the DEM to a grid of `res` metres.
#'   Bilinear interpolation is recommended to refine a coarse public DEM;
#'   nearest neighbour performs poorly at fine resolutions (Sanchez et al.,
#'   2024).
#' * `"mean"`, `"median"`, `"min"` and `"max"` aggregate blocks of cells to a
#'   coarser resolution (factor `round(res / current resolution)`).
#'
#' @param dem A `terra::SpatRaster` (or a path to a raster file) in a metric
#'   CRS, such as the output of [get_dem()].
#' @param res Target resolution in metres.
#' @param method One of `"bilinear"`, `"near"`, `"mean"`, `"median"`, `"min"`,
#'   `"max"`.
#'
#' @return A `terra::SpatRaster`.
#'
#' @references
#' Sanchez, R., Egli, P., Besomi, M., & Truffello, R. (2024). Assessing the
#' impact of Digital Elevation Model resolution on elevation gain estimations
#' in trail running. *2024 International Conference on Electrical, Computer
#' and Energy Technologies (ICECET)*. \doi{10.1109/ICECET61485.2024.10698606}
#'
#' @export
#'
#' @examples
#' dem = terra::rast(system.file("extdata", "test_dem.tif", package = "metrictrails"))
#' dem_utm = terra::project(dem, "EPSG:32719")
#' resample_dem(dem_utm, res = 5)
resample_dem = function(dem, res, method = c("bilinear", "near", "mean", "median", "min", "max")) {
  method = match.arg(method)
  if (is.character(dem)) {
    dem = terra::rast(dem)
  }
  if (terra::is.lonlat(dem)) {
    stop("The DEM must be in a metric CRS; project it first (e.g. terra::project()).", call. = FALSE)
  }
  if (method %in% c("bilinear", "near")) {
    e = terra::ext(dem)
    nc = ceiling((e$xmax - e$xmin) / res)
    nr = ceiling((e$ymax - e$ymin) / res)
    template = terra::rast(xmin = e$xmin, xmax = e$xmin + nc * res,
                           ymin = e$ymax - nr * res, ymax = e$ymax,
                           ncols = nc, nrows = nr, crs = terra::crs(dem))
    return(terra::resample(dem, template, method = method))
  }
  fact = round(res / terra::res(dem)[1])
  if (fact < 2) {
    stop("Aggregation needs 'res' to be at least twice the current resolution (",
         signif(terra::res(dem)[1], 3), " m).", call. = FALSE)
  }
  terra::aggregate(dem, fact = fact, fun = method, na.rm = TRUE)
}

#' Replace the elevation of a stream with values from a DEM
#'
#' @description
#' Extracts the elevation of every reading from a Digital Elevation Model and
#' replaces the raw elevation (or adds it as `ele_dem`). Elevation from an open
#' DEM gives consistent elevation gain across devices, independently of the
#' altitude sensor (Sanchez & Villena, 2020). This is the last step of the
#' pipeline, after [resample_stream()].
#'
#' @param data A stream with `lon` and `lat`.
#' @param dem A `terra::SpatRaster` or a path to a raster file. When `NULL`,
#'   the Copernicus DEM is read around the readings and refined to cells of 1 m in
#'   UTM (see [get_dem()]), only where the readings are.
#' @param z Deprecated and ignored (see [get_dem()]).
#' @param extract `"bilinear"` (interpolate between the four nearest cells) or
#'   `"simple"` (value of the cell).
#' @param pos_error Error (m) of the position across the track. On a path across a
#'   steep hillside, a few metres aside in the position are metres of false climb, so
#'   without a `dem` the elevation is fitted along each segment: the smoothest
#'   profile that agrees with the DEM within its error, which grows with the slope
#'   across the track. Where the path goes straight up, the DEM is followed closely.
#'   0 reads the DEM at every reading, with no fit.
#' @param replace If `TRUE`, `ele` is replaced; otherwise the column `ele_dem`
#'   is added.
#'
#' @return The stream with the new elevation.
#'
#' @references
#' Sanchez, R., & Villena, M. (2020). Comparative evaluation of wearable
#' devices for measuring elevation gain in mountain physical activities.
#' *Proceedings of the Institution of Mechanical Engineers, Part P: Journal of
#' Sports Engineering and Technology*, 234(4), 312-319.
#' \doi{10.1177/1754337120918975}
#'
#' @export
#'
#' @examples
#' f = system.file("extdata", "gpx_route.gpx", package = "metrictrails")
#' dem = system.file("extdata", "test_dem.tif", package = "metrictrails")
#' stream = ele_correction(read_stream(f), dem = dem, replace = FALSE)
#' summary(stream$ele - stream$ele_dem)
ele_correction = function(data, dem = NULL, z = NULL, extract = c("bilinear", "simple"), replace = TRUE, pos_error = 10) {
  extract = match.arg(extract)
  check_columns(data, c("lon", "lat"), "ele_correction")
  if (!is.null(z)) {
    warning("'z' is ignored: the DEM is no longer read from the Terrain Tiles.", call. = FALSE)
  }
  if (is.character(dem)) {
    dem = terra::rast(dem)
  }
  if (is.null(dem)) {
    # by squares of a quarter of a degree, each in its UTM zone: long streams, and
    # stray readings, need no larger grid
    ele = side = rep(NA_real_, nrow(data))
    slope = matrix(NA_real_, nrow(data), 2)
    ok = which(!is.na(data$lon) & !is.na(data$lat))
    for (i in split(ok, paste(floor(data$lon[ok] * 4), floor(data$lat[ok] * 4)))) {
      grid = copernicus_dem(data[i, ], buffer = 0)
      ele[i] = extract_1m(grid, data$lon[i], data$lat[i], extract)
      slope[i, ] = slope_dem(grid, data$lon[i], data$lat[i])
    }
    if (pos_error > 0) {
      ele = fit_track(data$lon, data$lat, ele, slope, segment_id(data), pos_error)
    }
  } else {
    pts = sf::sf_project(from = "EPSG:4326", to = terra::crs(dem),
                         pts = cbind(data$lon, data$lat), keep = TRUE)
    ele = terra::extract(dem[[1]], pts, method = extract)[, 1]
  }
  if (any(is.na(ele))) {
    warning(sum(is.na(ele)), " readings fall outside the DEM or in its empty cells and get NA elevation.", call. = FALSE)
  }
  if (replace) {
    data$ele = ele
  } else {
    data$ele_dem = ele
  }
  data
}
