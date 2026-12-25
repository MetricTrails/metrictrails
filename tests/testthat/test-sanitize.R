act = uniform_stream(read_stream(activity_file))

test_that("every smoothing method keeps the readings and shortens the noisy path", {
  raw_length = path_length(act)
  for (m in c("kalman", "loess", "gaussian", "savgol", "pipeline")) {
    s = sanitize_stream(act, method = m)
    expect_equal(nrow(s), nrow(act))
    expect_false(anyNA(s$lon))
    expect_lt(path_length(s), raw_length)
  }
  expect_equal(sanitize_stream(act, method = "none")$lon, act$lon)
})

test_that("red flags detect injected errors", {
  bad = act
  bad$lat[500] = bad$lat[500] + 0.01   # ~1.1 km jump in a few seconds
  bad$lat[700] = 95                    # impossible latitude
  bad$ele[900] = bad$ele[900] + 80     # elevation spike
  bad$time[1200] = bad$time[1199]      # repeated time
  s = sanitize_stream(bad, method = "none")
  expect_equal(nrow(s), nrow(bad) - 1)
  rep = attr(s, "sanitize_report")
  expect_equal(rep$flag_coord, 1)
  expect_true(s$flag_speed[500])
  expect_true(s$flag_accel[500])
  expect_true(s$flag_vert_speed[899])
  expect_true(s$flag_time[1199])
  expect_false(rep$flag_ele_rounding)

  dropped = sanitize_stream(bad, method = "none", action = "drop")
  expect_lt(nrow(dropped), nrow(s))
  interp = sanitize_stream(bad, method = "none", action = "interpolate")
  expect_equal(nrow(interp), nrow(s))
  expect_lt(abs(interp$lat[500] - act$lat[500]), 0.001)
})

test_that("sanitize_stream works without time and with a Tobler ceiling", {
  route = read_stream(route_file)
  s = sanitize_stream(route, method = "savgol")
  expect_equal(nrow(s), nrow(route))
  expect_error(sanitize_stream(route, method = "gaussian"), "time")
  tob = c(v1 = 3, m1 = -0.05, c_plus = 3.5, c_minus = -3.5)
  s2 = sanitize_stream(act, method = "none", tobler = tob)
  expect_gte(sum(s2$flag_speed), sum(sanitize_stream(act, method = "none")$flag_speed))
})

test_that("a missing time does not remove the position of any reading", {
  for (i in c(1, 100)) {
    late = act[1:300, ]
    late$time[i] = NA
    for (m in c("kalman", "loess", "gaussian", "savgol", "pipeline", "none")) {
      for (action in c("flag", "interpolate")) {
        s = sanitize_stream(late, method = m, action = action)
        expect_false(anyNA(s$lon))
        expect_lt(max(abs(s$lon - late$lon), abs(s$lat - late$lat)), 5e-4)
      }
    }
  }
})

test_that("a time that never increases is ignored with a warning", {
  still = act[1:300, ]
  still$time = 0
  expect_warning(s <- sanitize_stream(still, action = "drop"), "without time")
  expect_equal(nrow(s), 300)
  still$time = NA_real_
  expect_warning(s <- sanitize_stream(still), "without time")
  expect_false(anyNA(s$lon))
})

test_that("short segments are smoothed or refused, never displaced", {
  for (n in c(6, 10, 24)) {
    s = sanitize_stream(act[1:n, ], method = "pipeline")
    expect_lt(max(abs(s$lon - act$lon[1:n])), 5e-4)
  }
  expect_error(sanitize_stream(act[1:30, ], method = "loess"), "alpha")
  expect_error(sanitize_stream(act[1:100, ], method = "gaussian", bandwidth = 0), "bandwidth")
  expect_error(sanitize_stream(act[1:100, ], method = "savgol", sg_window = 3, sg_order = 5), "sg_order")
})
