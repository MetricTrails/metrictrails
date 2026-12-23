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

test_that("get_dem downloads terrain tiles", {
  skip_on_cran()
  skip_if_not_installed("curl")
  skip_if_offline("s3.amazonaws.com")
  dem = get_dem(act[1:50, ], z = 10, buffer = 100)
  expect_s4_class(dem, "SpatRaster")
  expect_false(terra::is.lonlat(dem))
})

test_that("get_dem reads the voids of the terrain tiles as NA, declared or not", {
  # a synthetic tile of 5 m with a void 40 cells wide, in the cache of get_dem()
  z = 14
  tx = 15155
  ty = 9493
  half = 20037508.342789244
  side = 2 * half / 2^z
  dest = file.path(tempdir(), sprintf("metrictrails_dem_%d_%d_%d.tif", z, tx, ty))
  on.exit(unlink(dest))
  lon = (tx + seq(0.3, 0.7, length.out = 205)) / 2^z * 360 - 180
  lat = atan(sinh(pi * (1 - 2 * (ty + 0.5) / 2^z))) * 180 / pi
  for (declared in c(TRUE, FALSE)) {
    v = matrix(5, 512, 512)
    v[, 237:276] = -32768
    tile = terra::rast(v, crs = "EPSG:3857", extent = terra::ext(-half + tx * side, -half + (tx + 1) * side,
                                                                  half - (ty + 1) * side, half - ty * side))
    terra::writeRaster(tile, dest, overwrite = TRUE, datatype = "FLT4S", NAflag = if (declared) -32768 else NaN)
    dem = get_dem(data.frame(lon = lon, lat = lat), buffer = 50)
    expect_warning(s <- ele_correction(data.frame(lon = lon, lat = lat), dem = dem), "voids")
    expect_true(sum(is.na(s$ele)) %in% 37:41)
    expect_equal(range(s$ele, na.rm = TRUE), c(5, 5), tolerance = 1e-6)
  }
})

test_that("get_dem drops the cells contaminated by voids and keeps steep terrain", {
  # synthetic tiles with the same profile in every row, in the cache of get_dem()
  z = 14
  tx = 15155
  ty = 9493
  half = 20037508.342789244
  side = 2 * half / 2^z
  dest = file.path(tempdir(), sprintf("metrictrails_dem_%d_%d_%d.tif", z, tx, ty))
  on.exit(unlink(dest))
  lon = (tx + seq(0.1, 0.9, length.out = 820)) / 2^z * 360 - 180
  lat = atan(sinh(pi * (1 - 2 * (ty + 0.5) / 2^z))) * 180 / pi
  s = data.frame(lon = lon, lat = lat)
  elevation = function(profile) {
    v = matrix(profile, 512, 512, byrow = TRUE)
    tile = terra::rast(v, crs = "EPSG:3857", extent = terra::ext(-half + tx * side, -half + (tx + 1) * side,
                                                                  half - (ty + 1) * side, half - ty * side))
    terra::writeRaster(tile, dest, overwrite = TRUE, datatype = "FLT4S")
    suppressWarnings(ele_correction(s, dem = get_dem(s, buffer = 50)))$ele
  }
  # by the water: a ramp from a void, and a shallower isolated cell
  water = rep(5, 512)
  water[121:125] = c(-14940, -13924, -9856, -4773, -690)
  water[161] = -60
  expect_equal(range(elevation(water), na.rm = TRUE), c(5, 5), tolerance = 1e-6)
  # by a mountain lake
  lake = rep(2000, 512)
  lake[161] = 1500
  expect_equal(range(elevation(lake), na.rm = TRUE), c(2000, 2000), tolerance = 1e-6)
  # the shore of the Dead Sea, slopes of 30 m per cell and a cliff of 200 m
  relief = c(rep(-430, 200), seq(-400, 20, by = 30), rep(20, 85), rep(220, 212))
  ele = elevation(relief)
  expect_false(anyNA(ele))
  expect_equal(range(ele), c(-430, 220), tolerance = 1e-6)
})
