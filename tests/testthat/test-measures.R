act = uniform_stream(read_stream(activity_file))

test_that("differential_stream computes consistent derivatives", {
  d = differential_stream(act)
  expect_equal(d$distance[nrow(d)], sum(d$delta_d))
  expect_equal(sum(d$dplus) - sum(d$dminus), act$ele[nrow(act)] - act$ele[1])
  expect_true(all(d$dplus >= 0 & d$dminus >= 0))
  expect_true(is.na(d$speed[1]))
  i = 100
  expect_equal(d$speed[i], d$delta_d[i] / d$delta_time[i])
  expect_equal(d$accel[i], (d$speed[i] - d$speed[i - 1]) / d$delta_time[i])
  expect_true(all(d$turn_angle >= 0 & d$turn_angle <= 180, na.rm = TRUE))
  h = differential_stream(act, distance = "haversine")
  expect_lt(abs(sum(h$delta_d) / sum(d$delta_d) - 1), 0.005)
})

test_that("summarise_stream aggregates per group", {
  s = summarise_stream(act)
  expect_equal(nrow(s), 1)
  expect_equal(s$km_effort, s$distance_2d / 1000 + s$elevation_gain / 100)
  act$half = ifelse(seq_len(nrow(act)) <= 1255, "a", "b")
  g = summarise_stream(act, by = "half")
  expect_equal(nrow(g), 2)
  expect_equal(g$half, c("a", "b"))
})

test_that("tobler_stream fits a frontier with both estimators", {
  s = act %>% sanitize_stream() %>% resample_stream(res = 2) %>% ele_correction(dem = dem_file)
  for (m in c("binned", "pinball")) {
    p = tobler_stream(s, method = m)
    expect_gt(p$v1, 1)
    expect_lt(p$v1, 8)
    expect_gt(p$c_plus, 0)
    expect_gt(p$r1, 0)
  }
  pb = tobler_stream(s, method = "pinball")
  # the fitted curve should leave about 1 - tau of the readings above it
  d = differential_stream(s)
  ok = is.finite(d$speed) & is.finite(d$slope) & d$speed > 0.1 & abs(d$slope) <= 0.6
  above = mean(d$speed[ok] > tobler_speed(d$slope[ok], pb))
  expect_lt(abs(above - 0.1), 0.05)
  expect_error(tobler_stream(read_stream(route_file)), "needs column")
})

test_that("tobler_speed accepts named and unnamed parameters", {
  p = c(v1 = 3, m1 = -0.05, c_plus = 3.5, c_minus = -3.5)
  expect_equal(tobler_speed(-0.05, p), 3)
  expect_equal(tobler_speed(0.2, unname(p)), tobler_speed(0.2, p))
  expect_lt(tobler_speed(0.3, p), tobler_speed(0, p))
  expect_lt(tobler_speed(-0.4, p), tobler_speed(-0.1, p))
})

test_that("fractal_stream recovers known dimensions", {
  line = tibble::tibble(lon = seq(-70.60, -70.50, length.out = 2000), lat = -33.4)
  expect_equal(fractal_stream(line)$dimension, 1, tolerance = 1e-3)

  # Koch curve: exact lengths at its self-similar scales, D = log(4) / log(3)
  koch = rbind(c(0, 0), c(9000, 0))
  for (depth in 1:5) {
    out = koch[1, , drop = FALSE]
    for (i in 1:(nrow(koch) - 1)) {
      a = koch[i, ]
      d = (koch[i + 1, ] - a) / 3
      peak = a + d + c(d[1] * cos(pi / 3) - d[2] * sin(pi / 3), d[1] * sin(pi / 3) + d[2] * cos(pi / 3))
      out = rbind(out, a + d, peak, a + 2 * d, koch[i + 1, ])
    }
    koch = out
  }
  ll = sf::sf_project("EPSG:32719", "EPSG:4326", cbind(koch[, 1] + 350000, koch[, 2] + 6300000))
  kc = tibble::tibble(lon = ll[, 1], lat = ll[, 2])
  fd = fractal_stream(kc, scales = 9000 / 3^(1:4))
  expect_equal(fd$scaling$length, 9000 * (4 / 3)^(1:4), tolerance = 1e-4)
  expect_equal(fd$dimension, log(4) / log(3), tolerance = 1e-4)

  s = summarise_stream(read_stream(activity_file), fractal = TRUE)
  expect_gt(s$fractal_dim, 1)
  expect_lt(s$fractal_dim, 1.5)
})

test_that("one invalid coordinate does not change the projection of the others", {
  bad = act[1:300, ]
  bad$lon[150] = 180
  bad$lat[150] = 180 # what some devices write without a fix
  expect_equal(attr(project_stream(bad), "epsg"), 32719)
  expect_equal(resolution_stream(bad)$q50, resolution_stream(act[1:300, ])$q50, tolerance = 0.02)
  bad$lon[150] = Inf
  expect_equal(resolution_stream(bad)$q50, resolution_stream(act[1:300, ])$q50, tolerance = 0.02)
})

test_that("a stream across the antimeridian is projected in a zone next to it", {
  s = tibble::tibble(lon = seq(179.99, 180.01, length.out = 200), lat = -17)
  s$lon = ifelse(s$lon > 180, s$lon - 360, s$lon)
  expect_true(attr(project_stream(s), "epsg") %in% c(32701, 32760))
  beside = tibble::tibble(lon = seq(179.95, 179.97, length.out = 200), lat = -17)
  expect_equal(summarise_stream(s)$distance_2d, summarise_stream(beside)$distance_2d, tolerance = 1e-3)
  expect_error(get_dem(s), "antimeridian")
})

test_that("streams that cannot be measured give a clear error", {
  expect_error(differential_stream(act[0, ]), "valid coordinates")
  expect_error(project_stream(data.frame(lon = "-70.5", lat = "-33.4")), "numeric")
  expect_error(sanitize_stream(data.frame(lon = c("1", "2", "3"), lat = 1:3)), "numeric")
  gap = act[1:300, ]
  gap$lon[5] = Inf
  expect_gt(fractal_stream(gap)$dimension, 1)
  gap$lon[5] = NA
  expect_error(summarise_stream(gap), "missing coordinates")
  expect_error(fractal_stream(act[1:100, ], scales = c(-5, 10)), "scales")
})

test_that("tobler_speed refuses parameters that are not one set of four", {
  p = data.frame(v1 = c(3, 4), m1 = 0, c_plus = 3, c_minus = -3)
  expect_equal(tobler_speed(0, p[1, ]), 3)
  expect_error(tobler_speed(0, p), "one set")
  expect_error(tobler_speed(0, c(3, 0)), "one set")
})

test_that("summarise_stream keeps the climb across missing elevations", {
  climb = tibble::tibble(lon = -70.6 + (0:100) * 1e-4, lat = -33.4, ele = 500 + 0:100)
  gaps = climb
  gaps$ele[c(5:9, 40, 41, 70)] = NA
  expect_equal(summarise_stream(gaps)$elevation_gain, 100)
  expect_equal(summarise_stream(gaps)$distance_3d, summarise_stream(climb)$distance_3d, tolerance = 1e-6)
  gaps$ele[1:3] = NA # nothing before it to compare with
  expect_equal(summarise_stream(gaps)$elevation_gain, 97)
  # the change between two segments is not a climb, with or without a gap
  gaps$segment = rep(1:2, c(40, 61))
  expect_equal(summarise_stream(gaps)$elevation_gain, 35 + 59)
})

test_that("the first reading of a segment is not idle", {
  line = tibble::tibble(lon = -70.6 + (0:99) * 1e-4, lat = -33.4, segment = rep(1:20, each = 5))
  s = summarise_stream(line)
  expect_equal(s$pct_idle, 0)
  expect_equal(s$resolution, resolution_stream(line)$mean)
})
