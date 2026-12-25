act = sanitize_stream(uniform_stream(read_stream(activity_file)))

test_that("resolution_stream reports the Nyquist resolution", {
  r = resolution_stream(act)
  expect_equal(nrow(r), 1)
  expect_equal(r$res, unname(stats::quantile(r$res, 1)))
  expect_gt(r$res, r$q50)
  both = resolution_stream(list(a = act, b = read_stream(route_file)))
  expect_equal(nrow(both), 2)
})

test_that("arclength resampling gives uniform spacing and keeps the ends", {
  # on a straight line the chord equals the arc length
  line = tibble::tibble(lon = seq(-70.60, -70.59, length.out = 50), lat = -33.4,
                        time = seq(0, 490, by = 10))
  out = resample_stream(line, res = 5)
  xy = sf::sf_project("EPSG:4326", "EPSG:32719", cbind(out$lon, out$lat))
  step = sqrt(diff(xy[, 1])^2 + diff(xy[, 2])^2)
  expect_lt(max(step) - min(step), 1e-6)
  expect_gte(min(step), 5 - 1e-6)
  expect_lt(max(step), 5.2)
  expect_equal(out$lon[c(1, nrow(out))], line$lon[c(1, 50)], tolerance = 1e-9)
  expect_equal(out$time[c(1, nrow(out))], c(0, 490), tolerance = 1e-6)

  r = resample_stream(act, res = 5)
  expect_true(all(diff(r$time) >= 0))
  expect_equal(r$time[nrow(r)], act$time[nrow(act)], tolerance = 1e-6)
  expect_equal(attr(r, "res"), 5)
})

test_that("coarser resolution shortens the path (fractal effect)", {
  l1 = path_length(resample_stream(act, res = 1))
  l20 = path_length(resample_stream(act, res = 20))
  expect_lt(l20, l1)
  expect_equal(attr(resample_stream(act), "res"), 5) # the same for every stream
  nyq = resample_stream(act, res = "nyquist")
  expect_equal(attr(nyq, "res"), resolution_stream(act)$res)
})

test_that("simplify method and segments", {
  s = resample_stream(act, res = 5, method = "simplify")
  expect_lt(nrow(s), nrow(act))
  two = act
  two$segment[1201:nrow(two)] = 2L
  r = resample_stream(two, res = 5)
  expect_equal(sort(unique(r$segment)), c(1, 2))
  expect_error(resample_stream(act, res = -1), "positive")
})

test_that("columns called x and y do not replace the position", {
  extra = act[1:300, ]
  extra$x = seq_len(300)
  extra$y = -1
  a = resample_stream(extra, res = 5)
  b = resample_stream(act[1:300, ], res = 5)
  expect_equal(a[, names(b)], b, ignore_attr = TRUE)
  expect_equal(range(a$x), c(1, 300))
})

test_that("resample_stream explains missing coordinates and a missing resolution", {
  gap = act[1:300, ]
  gap$lon[5] = NA
  expect_error(resample_stream(gap, res = 5), "missing coordinates")
  expect_error(resample_stream(act, res = NA_real_), "positive number")
})

test_that("segments shorter than the resolution keep their ends", {
  line = tibble::tibble(lon = -70.6 + (0:99) * 2 / 93000, lat = -33.4, time = 0:99, segment = rep(1:20, each = 5))
  r = resample_stream(line, res = 50)
  expect_equal(nrow(r), 40)
  expect_equal(summarise_stream(r)$distance_2d, summarise_stream(line)$distance_2d, tolerance = 1e-6)
  expect_error(resample_stream(line[c(1, 1, 1), ]), "does not move")
})

test_that("stops at the ends keep the duration", {
  stop = tibble::tibble(lon = -70.6 + c(rep(0, 30), 1:100, rep(100, 30)) * 3 / 93000, lat = -33.4, time = 0:159)
  stop$timestamp = as.POSIXct("2026-01-01", tz = "UTC") + stop$time
  r = resample_stream(stop, res = 5)
  expect_equal(range(r$time), c(0, 159))
  expect_equal(range(r$timestamp), range(stop$timestamp))
  expect_true(all(diff(r$time) > 0))
})
