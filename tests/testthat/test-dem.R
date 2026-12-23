act = uniform_stream(read_stream(activity_file))

test_that("ele_correction extracts DEM elevation", {
  s = ele_correction(act, dem = dem_file, replace = FALSE)
  expect_false(anyNA(s$ele_dem))
  expect_lt(stats::median(abs(s$ele - s$ele_dem)), 30)
  s2 = ele_correction(act, dem = terra::rast(dem_file), extract = "simple")
  expect_false(anyNA(s2$ele))
})

test_that("resample_dem refines and aggregates", {
  dem = terra::rast(dem_file)
  fine = resample_dem(dem, 2)
  expect_equal(terra::res(fine), c(2, 2))
  coarse = resample_dem(dem, 40, method = "mean")
  expect_gt(terra::res(coarse)[1], 30)
  expect_error(resample_dem(dem, 1, method = "max"), "twice")
  expect_error(resample_dem(terra::project(dem, "EPSG:4326"), 2), "metric")
})

# a made-up terrain in place of the files of the Copernicus DEM
fake = function(south, west, rows, cols, f) {
  width = if (south >= 50) 2400 else 3600
  col0 = min(floor(cols[1] * width), width - 1)
  col1 = min(ceiling(cols[2] * width), width - 1)
  list(values = outer(south + 1 - (rows[1]:rows[2]) / 3600, west + (col0:col1) / width, f), width = width, col0 = col0)
}
line = function(lon, lat) data.frame(lon = seq(lon[1], lon[2], length.out = 40), lat = seq(lat[1], lat[2], length.out = 40))

test_that("the Copernicus DEM keeps its cells in place, across files", {
  plane = function(lat, lon) 1000 * lat + 700 * lon
  read = function(...) fake(..., f = plane)
  # one file, four files, files of different width, the equator and Greenwich
  for (s in list(act[1:300, c("lon", "lat")], line(c(-71.01, -70.99), c(-32.99, -33.01)),
                 line(c(13.98, 14.03), c(49.98, 50.02)), line(c(-0.01, 0.01), c(0.01, -0.01)))) {
    for (smooth in c(0, 30)) {
      ele = ele_correction(s, dem = copernicus_dem(s, buffer = 100, smooth = smooth, read = read))$ele
      expect_lt(max(abs(ele - plane(s$lat, s$lon))), if (max(s$lat) > 50) 0.35 else 1e-4)
    }
  }
})

test_that("a stream of any extent is corrected, by squares", {
  plane = function(lat, lon) 1000 * lat + 700 * lon
  local_mocked_bindings(read_copernicus = function(...) fake(..., f = plane), .package = "metrictrails")
  s = rbind(line(c(-71.01, -70.4), c(-32.99, -33.6)), data.frame(lon = c(0, NA), lat = c(0, 5)), line(c(100, 100.01), c(40, 40.01)))
  expect_warning(ele <- ele_correction(s)$ele, "1 readings")
  expect_lt(max(abs(ele - plane(s$lat, s$lon)), na.rm = TRUE), 1e-3)
  expect_equal(which(is.na(ele)), 42)
})

test_that("the standard grid has cells of 1 m on whole metres, and ele_correction() reads it", {
  hills = function(lat, lon) 500 + 200 * sin(lat * 600) * cos(lon * 500)
  local_mocked_bindings(read_copernicus = function(...) fake(..., f = hills), .package = "metrictrails")
  s = line(c(-70.58, -70.57), c(-33.36, -33.35))
  dem = get_dem(s, buffer = 20)
  expect_equal(terra::res(dem), c(1, 1))
  expect_equal(as.vector(terra::ext(dem)) %% 1, rep(0, 4), ignore_attr = TRUE)
  for (extract in c("bilinear", "simple")) {
    expect_lt(max(abs(ele_correction(s, extract = extract, pos_error = 0)$ele - ele_correction(s, dem = dem, extract = extract)$ele)), 0.1)
  }
  # without the fit, a reading has the same elevation whatever stream it is in
  expect_equal(ele_correction(s[5, ])$ele, ele_correction(s, pos_error = 0)$ele[5])
  expect_gt(terra::res(get_dem(s, res = NULL, buffer = 20))[1], 20)
  expect_equal(terra::res(get_dem(s, res = 100, method = "mean", buffer = 500))[1], 100, tolerance = 0.2)
})

test_that("the profile is the exact minimum", {
  set.seed(1)
  n = 60
  h = stats::runif(n - 1, 0.6, 30)
  y = cumsum(stats::rnorm(n))
  w = stats::runif(n)
  w[c(1:3, 20, n)] = 0
  D = matrix(0, n - 2, n)
  for (i in seq_len(n - 2)) D[i, i:(i + 2)] = c(1 / h[i], -1 / h[i] - 1 / h[i + 1], 1 / h[i + 1])
  A = diag(w) + 1e4 * t(D) %*% diag(2 / (h[-(n - 1)] + h[-1])) %*% D
  expect_equal(smooth_profile(y, w, h, 1e4), as.vector(solve(A, w * y)), tolerance = 1e-8)
})

test_that("the fit removes the climb that a wrong position adds on a hillside, not the real one", {
  # a slope of 40% to the north
  local_mocked_bindings(read_copernicus = function(...) fake(..., f = function(lat, lon) (lat + 33.5) * 111132 * 0.4), .package = "metrictrails")
  set.seed(1)
  s = data.frame(lon = seq(-70.55, -70.5, length.out = 600), lat = -33.45)
  gain = function(s, ...) summarise_stream(ele_correction(s, ...))$elevation_gain
  aside = s
  aside$lat = aside$lat + as.vector(stats::filter(stats::rnorm(620, 0, 8), rep(1 / 3, 3)))[11:610] / 111132
  expect_gt(gain(aside, pos_error = 0), 300)
  expect_lt(gain(aside), 0.25 * gain(aside, pos_error = 0))
  # straight up and down, 200 m at a time
  up = data.frame(lon = -70.55, lat = -33.45 + abs((seq(0, 4000, 10) + 200) %% 400 - 200) / 111132)
  expect_gt(gain(up), 0.9 * gain(up, pos_error = 0))
  # the spacing of the readings changes little
  some = aside[seq(1, 600, 2), ]
  expect_lt(abs(gain(some) - gain(aside)), 0.3 * gain(aside))
})

test_that("smoothing removes the noise of the cells and keeps the hills", {
  set.seed(1)
  s = line(c(-70.6, -70.5), c(-33.4, -33.4))
  gain = function(f, smooth) {
    set.seed(1)
    summarise_stream(ele_correction(s, dem = copernicus_dem(s, smooth = smooth, read = function(...) fake(..., f = f))))$elevation_gain
  }
  flat = function(lat, lon) stats::rnorm(length(lat))
  hill = function(lat, lon) 300 * exp(-((lon + 70.55) / 0.01)^2)
  expect_lt(gain(flat, 30), 0.5 * gain(flat, 0))
  expect_gt(gain(hill, 30), 0.98 * gain(hill, 0))
})

test_that("empty cells and files that do not exist are NA, and other failures stop", {
  s = line(c(-72.01, -71.99), c(-33.5, -33.51))
  sea = function(south, west, rows, cols) if (west == -73) NULL else fake(south, west, rows, cols, function(lat, lon) lat * 0 + 5)
  expect_warning(ele <- ele_correction(s, dem = copernicus_dem(s, read = sea))$ele, "NA elevation")
  expect_true(all(is.na(ele[s$lon < -72.0005])))
  expect_equal(ele[s$lon > -71.999], rep(5, sum(s$lon > -71.999)))
  expect_error(copernicus_dem(s, read = function(...) stop("down")), "down")
  expect_error(copernicus_dem(s, max_tiles = 1, read = sea), "max_tiles")
  expect_warning(try(ele_correction(s, dem = dem_file, z = 14), silent = TRUE), "ignored")
})

test_that("get_dem reads the Copernicus DEM", {
  skip_on_cran()
  skip_if_not_installed("curl")
  skip_if_offline("planetarycomputer.microsoft.com")
  dem = get_dem(act[1:50, ], buffer = 20)
  expect_s4_class(dem, "SpatRaster")
  expect_false(terra::is.lonlat(dem))
  s = ele_correction(act, replace = FALSE)
  expect_lt(stats::median(abs(s$ele - s$ele_dem)), 30)
})
