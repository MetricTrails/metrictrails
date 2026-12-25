#' Match a stream to a known reference trail
#'
#' @description
#' Temporal alignment of a stream along a reference trail that the athlete is
#' known to have followed (for example, rounds on a trail measured with a
#' high-precision protocol). For every reading the function estimates where
#' the athlete was along the reference, under the constraints that the
#' athlete never moves backwards and never exceeds a physiologically plausible
#' speed for the local slope.
#'
#' The unknown is the sequence of reference vertices \eqn{S = (j_1, \dots, j_n)},
#' non-decreasing along the direction of travel, that minimises
#'
#' \deqn{J(S) = \sum_i d^2(obs_i, ref_{j_i}) + \lambda^{-2} \sum_i pen(j_{i-1}, j_i, \Delta t_i)}
#'
#' where \eqn{d} is the horizontal (or 3D) distance and \eqn{pen} the squared
#' excess of the horizontal, vertical and total speeds along the reference over
#' the Tobler ceiling (`tobler_speed() * tol_factor`). Transitions whose total
#' speed exceeds the ceiling (with slope clipped to `slope_clip`) are not
#' allowed; staying on the same vertex is always allowed, so a solution always
#' exists. Because \eqn{J} is a sum of terms that depend on one reading or on
#' two consecutive readings, the global minimum is found exactly with dynamic
#' programming (Viterbi algorithm).
#'
#' The reference should come out of the full pipeline (sanitized, resampled at
#' a fine resolution, with DEM elevation), because the matched stream takes its
#' coordinates and elevation from it. The match advances by whole
#' vertices, so a reference that is coarse for the interval between readings is
#' refined inside the function: vertices are interpolated on its segments until
#' the speed ceiling spans at least 8 of them between two readings. When
#' `max_cells` does not allow it, the match can fall behind the readings, and a
#' warning says so.
#'
#' @param data A stream with `lon`, `lat` and `time` (and `ele` when
#'   `dims = 3`).
#' @param reference The reference trail, with `lon`, `lat` and preferably
#'   `ele`, ordered along the trail.
#' @param params Tobler parameters, output of [tobler_stream()] or a vector
#'   accepted by [tobler_speed()].
#' @param direction Direction of travel along the reference: `"auto"` (from the
#'   order of the projected readings), `"forward"` or `"reverse"`.
#' @param by Optional name of a column splitting `data` into independent rounds;
#'   each round is matched separately (and its direction detected separately).
#' @param dims `2` (horizontal distance) or `3` (include elevation) in the
#'   distance term.
#' @param lambda Weight of the speed penalty (larger values weaken it).
#' @param tol_factor Tolerance factor applied to the Tobler ceiling.
#' @param slope_clip Slope clipping used by the hard speed constraint.
#' @param max_cells Maximum size of the dynamic programming table
#'   (readings x vertices) for one round.
#'
#' @return The stream with:
#' * `lon`, `lat`, `ele`: matched position on the reference (the
#'   original values are kept in `lon_obs`, `lat_obs`, `ele_obs`); `ele` is `NA`
#'   when the reference has no elevation;
#' * `s_ref`: matched position, as distance along the reference (m);
#' * `ref_index`: row of `reference` nearest to the matched position;
#' * `offset_d`: horizontal distance between the original reading and the
#'   matched position (m);
#' * `offset_along`, `offset_cross`: the same offset decomposed along the
#'   local direction of travel of the reference (positive when the reading is
#'   ahead) and across it (positive to the left), so that
#'   `offset_d^2 = offset_along^2 + offset_cross^2`;
#' * `speed_h`, `speed_v`, `speed_total`, `slope_ref`: kinematics along the
#'   reference after matching.
#'
#' A quality-control report is stored in `attr(x, "match_report")`: readings
#' per reference vertex (maximum and number of vertices above
#' `max(2, ceiling(n / m))`), share of transitions at the speed ceiling,
#' objective value and offset summaries, per round.
#'
#' @references
#' Sanchez, R. (2025). Human trajectory mapping in ecological contexts: a
#' framework for reliable space-time localization. *ANZSCPB Conference 2025*,
#' Sippy Downs, Australia.
#'
#' Forney, G. D. (1973). The Viterbi algorithm. *Proceedings of the IEEE*,
#' 61(3), 268-278. \doi{10.1109/PROC.1973.9030}
#'
#' @seealso [tobler_stream()], [detect_stream()]
#' @export
#'
#' @examples
#' act = read_stream(system.file("extdata", "gpx_activity.gpx", package = "metrictrails"))
#' route = read_stream(system.file("extdata", "gpx_route.gpx", package = "metrictrails"))
#' dem = system.file("extdata", "test_dem.tif", package = "metrictrails")
#' ref = route %>% resample_stream(res = 5) %>% ele_correction(dem = dem)
#' act = act[1:300, ] %>% uniform_stream() %>% sanitize_stream() %>%
#'   ele_correction(dem = dem)
#' params = c(v1 = 3.5, m1 = 0.1, c_plus = 3.2, c_minus = -0.5)
#' matched = match_stream(act, ref, params)
#' summary(matched$offset_d)
match_stream = function(data, reference, params, direction = c("auto", "forward", "reverse"),
                        by = NULL, dims = 2, lambda = 1, tol_factor = 1.1, slope_clip = 0.6,
                        max_cells = 5e7) {
  direction = match.arg(direction)
  check_columns(data, c("lon", "lat", "time", if (dims == 3) "ele", by), "match_stream")
  check_columns(reference, c("lon", "lat", if (dims == 3) "ele"), "match_stream")
  data = tibble::as_tibble(data)

  # reference arrays (metres)
  epsg = utm_epsg(reference$lon, reference$lat)
  rxy = to_metric(reference$lon, reference$lat, epsg)
  has_ele = "ele" %in% names(reference)
  rz = if (has_ele) reference$ele else rep(0, nrow(reference))
  if (any(is.na(rxy)) || any(is.na(rz))) {
    stop("The reference has missing coordinates or elevations.", call. = FALSE)
  }
  if (nrow(rxy) < 2) {
    stop("The reference needs at least 2 readings.", call. = FALSE)
  }
  rs = c(0, cumsum(sqrt(diff(rxy[, 1])^2 + diff(rxy[, 2])^2)))
  m = nrow(rxy)
  check_positions(to_metric(data$lon, data$lat, epsg), "match_stream")

  if (is.null(by)) {
    group = rep(1L, nrow(data))
  } else {
    group = match(data[[by]], unique(data[[by]]))
  }

  out = data
  out$lon_obs = data$lon
  out$lat_obs = data$lat
  if ("ele" %in% names(data)) out$ele_obs = data$ele
  new_cols = c("ref_index", "s_ref", "offset_d", "offset_cross", "offset_along",
               "speed_h", "speed_v", "speed_total", "slope_ref")
  for (col in new_cols) out[[col]] = NA_real_
  out$ele = NA_real_
  report = NULL
  slopes = seq(-slope_clip, slope_clip, by = 0.01)
  v_top = max(tobler_speed(slopes, params) * tol_factor * sqrt(1 + slopes^2))
  given = list(xy = rxy, z = rz, s = rs)
  behind = FALSE

  for (g in unique(group)) {
    rows = which(group == g)
    oxy = to_metric(data$lon[rows], data$lat[rows], epsg)
    t = data$time[rows]
    n = length(rows)
    rs = given$s
    m = length(rs)
    if (n * m > max_cells) {
      stop("Round with ", n, " readings and a reference of ", m, " vertices exceeds 'max_cells'; ",
           "split the stream into rounds or use a coarser reference.", call. = FALSE)
    }

    # vertices close enough for the speed ceiling to span 8 between two readings
    interval = diff(t)
    interval = interval[which(interval > 0)]
    reach = if (length(interval) > 0) v_top * stats::median(interval) else Inf
    fine = refine_line(given, max(reach / 8, rs[length(rs)] / (max_cells / n - nrow(given$xy))))
    behind = behind || stats::median(diff(fine$s)) > reach / 2
    rxy = fine$xy
    rz = fine$z
    rs = fine$s
    m = length(rs)

    # orthogonal projection of every reading on the reference line
    proj = project_on_line(oxy[, 1], oxy[, 2], rxy[, 1], rxy[, 2], rs)

    dir_g = direction
    if (dir_g == "auto") {
      inner = seq(ceiling(0.1 * n), max(ceiling(0.1 * n), floor(0.9 * n)))
      rho = suppressWarnings(stats::cor(seq_along(inner), proj$s[inner], method = "spearman"))
      dir_g = if (!is.na(rho) && rho < 0) "reverse" else "forward"
    }

    # work along the direction of travel
    ord = if (dir_g == "forward") 1:m else m:1
    gx = rxy[ord, 1]
    gy = rxy[ord, 2]
    gz = rz[ord]
    gs = if (dir_g == "forward") rs else rs[m] - rs[ord]
    oz = if (dims == 3) data$ele[rows] else NULL

    path = viterbi_match(oxy[, 1], oxy[, 2], oz, t, gx, gy, gz, gs, params,
                         lambda, tol_factor, slope_clip)
    j = path$j
    j_ref = ord[j]

    # rows of the reference, and its own coordinates at its own vertices
    row = findInterval(rs[j_ref], (given$s[-1] + given$s[-length(given$s)]) / 2) + 1
    exact = given$s[row] == rs[j_ref]
    ll = to_lonlat(rxy[j_ref, 1], rxy[j_ref, 2], epsg)
    out$lon[rows] = ifelse(exact, reference$lon[row], ll[, "lon"])
    out$lat[rows] = ifelse(exact, reference$lat[row], ll[, "lat"])
    out$ele[rows] = rz[j_ref]
    out$ref_index[rows] = row
    out$s_ref[rows] = rs[j_ref]
    out$offset_d[rows] = sqrt((oxy[, 1] - rxy[j_ref, 1])^2 + (oxy[, 2] - rxy[j_ref, 2])^2)
    # decompose the offset along and across the local direction of travel
    prev_j = pmax(j - 1, 1)
    next_j = pmin(j + 1, m)
    tx = gx[next_j] - gx[prev_j]
    ty = gy[next_j] - gy[prev_j]
    norm = sqrt(tx^2 + ty^2)
    norm[norm == 0] = NA
    tx = tx / norm
    ty = ty / norm
    ex = oxy[, 1] - gx[j]
    ey = oxy[, 2] - gy[j]
    out$offset_along[rows] = ex * tx + ey * ty
    out$offset_cross[rows] = tx * ey - ty * ex

    ds = c(NA, diff(gs[j]))
    dz = c(NA, diff(gz[j]))
    dt = c(NA, diff(t))
    ok = !is.na(dt) & dt > 0
    out$speed_h[rows] = ifelse(ok, ds / dt, NA)
    out$speed_v[rows] = ifelse(ok, abs(dz) / dt, NA)
    out$speed_total[rows] = ifelse(ok, sqrt(ds^2 + dz^2) / dt, NA)
    out$slope_ref[rows] = ifelse(!is.na(ds) & ds > 0, dz / ds, NA)

    load = tabulate(row, nbins = length(given$s))
    cap = max(2, ceiling(n / length(given$s)))
    slope_c = pmin(pmax(ifelse(!is.na(ds) & ds > 0, dz / ds, 0), -slope_clip), slope_clip)
    ceiling_h = tobler_speed(slope_c, params) * tol_factor
    at_ceiling = ok & ds > 0 & (ds / dt) >= 0.98 * ceiling_h
    report = rbind(report, tibble::tibble(
      group = if (is.null(by)) NA else data[[by]][rows[1]],
      direction = dir_g,
      n = n,
      vertices_used = sum(load > 0),
      max_per_vertex = max(load),
      vertices_over_cap = sum(load > cap),
      pct_at_ceiling = 100 * mean(at_ceiling[ok]),
      objective = path$objective,
      offset_median = stats::median(out$offset_d[rows]),
      offset_q95 = stats::quantile(out$offset_d[rows], 0.95, names = FALSE)
    ))
  }

  if (behind) {
    warning("The reference is too coarse for this stream and 'max_cells' does not allow to refine it: the match can ",
            "fall behind. Split the stream into rounds or raise 'max_cells'.", call. = FALSE)
  }
  if (!has_ele) {
    out$ele = out$speed_v = out$slope_ref = NA_real_ # the reference has none
  }
  attr(out, "match_report") = report
  out
}

# Line with vertices at most `step` metres apart: the ones it has, and others
# interpolated on its segments
refine_line = function(line, step) {
  len = diff(line$s)
  parts = if (step > 0) pmax(1, ceiling(len / step)) else 1
  if (all(parts == 1)) {
    return(line)
  }
  i = c(rep(seq_along(len), parts), length(line$s))
  u = c((sequence(parts) - 1) / rep(parts, parts), 0)
  mid = function(v) v[i] + u * (v[pmin(i + 1, length(v))] - v[i])
  list(xy = cbind(x = mid(line$xy[, 1]), y = mid(line$xy[, 2])), z = mid(line$z), s = mid(line$s))
}

# Orthogonal projection of points on a polyline: distance along the line (s)
# and signed perpendicular distance (positive to the left of the line). The
# nearest segment of every point is found exactly with GEOS (sf).
project_on_line = function(px, py, rx, ry, rs) {
  m = length(rx)
  segments = sf::st_sfc(lapply(seq_len(m - 1), function(i) {
    sf::st_linestring(rbind(c(rx[i], ry[i]), c(rx[i + 1], ry[i + 1])))
  }))
  points = sf::st_sfc(lapply(seq_along(px), function(i) sf::st_point(c(px[i], py[i]))))
  a = sf::st_nearest_feature(points, segments)
  b = a + 1
  dx = rx[b] - rx[a]
  dy = ry[b] - ry[a]
  len2 = dx^2 + dy^2
  u = ifelse(len2 > 0, ((px - rx[a]) * dx + (py - ry[a]) * dy) / len2, 0)
  u = pmin(pmax(u, 0), 1)
  qx = rx[a] + u * dx
  qy = ry[a] + u * dy
  d = sqrt((px - qx)^2 + (py - qy)^2)
  side = sign(dx * (py - qy) - dy * (px - qx))
  list(s = rs[a] + u * sqrt(len2), cross = side * d)
}

# Exact minimisation of the matching objective by dynamic programming
viterbi_match = function(ox, oy, oz, t, gx, gy, gz, gs, params, lambda, tol_factor, slope_clip) {
  n = length(ox)
  m = length(gx)
  slopes = seq(-slope_clip, slope_clip, by = 0.01)
  v_top = max(tobler_speed(slopes, params) * tol_factor * sqrt(1 + slopes^2))

  unary = function(i) {
    u = (ox[i] - gx)^2 + (oy[i] - gy)^2
    if (!is.null(oz)) u = u + (oz[i] - gz)^2
    u
  }

  # cost of advancing k vertices in dt seconds, Inf when not allowed
  cost = function(k, dt) {
    from = 1:(m - k)
    to = from + k
    ds = gs[to] - gs[from]
    dz = gz[to] - gz[from]
    slope = ifelse(ds > 0, dz / ds, 0)
    slope_c = pmin(pmax(slope, -slope_clip), slope_clip)
    vh_c = tobler_speed(slope_c, params) * tol_factor
    allowed = ds == 0 | sqrt(ds^2 + dz^2) / dt <= vh_c * sqrt(1 + slope_c^2) + 1e-9
    vh = tobler_speed(slope, params) * tol_factor
    excess = pmax(ds / dt - vh, 0)
    pen = excess^2 * (1 + slope^2 + (1 + slope^2)) / lambda^2
    pen[ds == 0] = 0
    pen[!allowed] = Inf
    pen
  }
  costs = list() # by interval, because a recording repeats a few of them
  room = 2e7     # numbers kept in memory

  D = unary(1)
  back = matrix(0L, nrow = n, ncol = m)
  for (i in seq_len(n)[-1]) {
    dt = t[i] - t[i - 1]
    best = D
    arg = seq_len(m)
    if (!is.na(dt) && dt > 0) {
      k_max = max(findInterval(gs + v_top * dt, gs) - seq_len(m))
      key = format(dt, digits = 17)
      kept = costs[[key]]
      if (is.null(kept) && k_max * m <= room) {
        kept = lapply(seq_len(k_max), cost, dt = dt)
        costs[[key]] = kept
        room = room - k_max * m
      }
      for (k in seq_len(k_max)) {
        pen = if (is.null(kept)) cost(k, dt) else kept[[k]]
        from = 1:(m - k)
        cand = D[from] + pen
        update = which(cand < best[from + k])
        best[update + k] = cand[update]
        arg[update + k] = update
      }
    }
    D = best + unary(i)
    back[i, ] = arg
  }

  j = integer(n)
  j[n] = which.min(D)
  for (i in rev(seq_len(n)[-1])) {
    j[i - 1] = back[i, j[i]]
  }
  list(j = j, objective = min(D))
}
