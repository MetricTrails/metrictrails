# Golden cases for the parity tests of the JavaScript and Python ports: every case is
# one call of the installed metrictrails, with its inputs and its result.
# Run: Rscript parity/make_golden.R <output folder> (needs jsonlite, and internet for
# the cases that read the Copernicus DEM)

library(metrictrails)

golden = commandArgs(trailingOnly = TRUE)[1]
dir.create(file.path(golden, "inputs"), recursive = TRUE, showWarnings = FALSE)
extdata = function(f) system.file("extdata", f, package = "metrictrails")
is_dev = "pos_error" %in% names(formals(ele_correction)) # arguments after 1.0.0

write_json = function(x, file) {
  writeLines(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA, na = "null", null = "null"), file)
}

# a table as <name>.csv, 17 significant digits, and the type of its columns
write_table = function(data, name) {
  types = vector("list", ncol(data))
  names(types) = names(data)
  text = as.data.frame(data)
  for (column in names(data)) {
    v = data[[column]]
    if (inherits(v, "POSIXct")) {
      types[[column]] = "timestamp"
    } else {
      types[[column]] = typeof(v)
    }
    if (types[[column]] %in% c("timestamp", "double")) {
      v = as.numeric(v)
      text[[column]] = ifelse(is.na(v), NA, sprintf("%.17g", v))
    }
  }
  quoted = which(unlist(types) == "character")
  utils::write.csv(text, file.path(golden, paste0(name, ".csv")), row.names = FALSE, quote = quoted, fileEncoding = "UTF-8")
  write_json(types, file.path(golden, paste0(name, ".types.json")))
}

# ---- inputs --------------------------------------------------------------------

activity = uniform_stream(read_stream(extdata("gpx_activity.gpx")))
route = uniform_stream(read_stream(extdata("gpx_route.gpx")))

segments = activity[1:900, ]
segments$segment = rep(1:3, times = c(300, 7, 593))

# a pause, missing values and times with milliseconds
fractional = activity[1:120, ]
fractional$segment = rep(1:2, each = 60)
fractional$timestamp = fractional$timestamp + rep(c(0, 0.25, 0.5, 0.125), 30)
fractional$time = as.numeric(fractional$timestamp - fractional$timestamp[1], units = "secs")
fractional$power = 200 + seq_len(120)
fractional$ele[7] = NA
fractional$hr[5] = NA

# errors of position, elevation and time for the flags
spikes = activity[1:600, ]
spikes$lon[100] = spikes$lon[100] + 0.002
spikes$lat[250:251] = spikes$lat[250:251] - 0.001
spikes$ele[300] = spikes$ele[300] + 60
spikes$lon[2] = spikes$lon[2] + 0.001
spikes$lon[400] = 0
spikes$lat[400] = 0
spikes$time[450] = spikes$time[449]
spikes$time[500:600] = spikes$time[500:600] + 120

no_time = activity[1:800, c("lon", "lat", "ele", "segment")]
flat = activity[1:800, c("lon", "lat")]
half = activity[1:1200, ]
back = activity[2510:1, ]
back$time = activity$time
there_and_back = rbind(activity, back)
there_and_back$time = seq_len(nrow(there_and_back)) - 1
reference = ele_correction(resample_stream(route, res = 2), dem = extdata("test_dem.tif"))
clean = sanitize_stream(activity)
clean_part = clean[1:400, ]
rounds = clean[1:300, c("lon", "lat", "ele", "time")]
rounds$round = rep(c("a", "b"), each = 150)
params = tobler_stream(activity)
strava = as.data.frame(strava_streams)
strava_uniform = uniform_stream(strava)
named = data.frame(Latitude = activity$lat[1:50], Longitude = activity$lon[1:50], Altitude = activity$ele[1:50],
                   Time = format(activity$timestamp[1:50], "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), device = rep(c("x", NA), 25))
slopes = data.frame(slope = c(seq(-0.8, 0.8, by = 0.05), NA))

inputs = list(activity = activity, route = route, segments = segments, fractional = fractional, spikes = spikes,
              no_time = no_time, flat = flat, half = half, back = back, there_and_back = there_and_back,
              reference = reference, clean = clean, clean_part = clean_part, rounds = rounds, params = params,
              strava = strava, strava_uniform = strava_uniform, named = named, slopes = slopes)
for (name in names(inputs)) {
  write_table(inputs[[name]], file.path("inputs", name))
}
if (is_dev) {
  # across the corner of four files of the Copernicus DEM, and from one width of file to another
  inputs$corner = data.frame(lon = seq(-71.01, -70.99, length.out = 80), lat = seq(-32.99, -33.01, length.out = 80))
  inputs$wider = data.frame(lon = seq(13.98, 14.03, length.out = 80), lat = seq(49.98, 50.02, length.out = 80))
  inputs$harbour = data.frame(lon = seq(153.005, 153.055, length.out = 200), lat = seq(-27.5, -27.435, length.out = 200))
  for (name in c("corner", "wider", "harbour")) {
    write_table(inputs[[name]], file.path("inputs", name))
  }
}

# ---- cases ---------------------------------------------------------------------

cases = list()
add = function(name, fun, on = list(), args = list()) {
  cases[[name]] <<- list(fun = fun, on = on, args = args)
}
tobler = list(v1 = 3.3, m1 = -0.05, c_plus = 3.5, c_minus = 2.5)
dem = "test_dem.tif"

add("read_activity", "read_stream", args = list(file = "gpx_activity.gpx"))
add("read_route", "read_stream", args = list(file = "gpx_route.gpx"))
add("uniform_strava", "uniform_stream", list(data = "strava"))
add("uniform_named", "uniform_stream", list(data = "named"))
add("differential", "differential_stream", list(data = "activity"))
add("differential_segments", "differential_stream", list(data = "segments"))
add("differential_haversine", "differential_stream", list(data = "segments"), list(distance = "haversine", idle = 1))
add("differential_flat", "differential_stream", list(data = "flat"))
add("differential_gaps", "differential_stream", list(data = "fractional"))
add("project", "project_stream", list(data = "activity"))
add("project_epsg", "project_stream", list(data = "route"), list(epsg = 32718))
add("resolution", "resolution_stream", list(data = "activity"))
add("resolution_q", "resolution_stream", list(data = "segments"), list(q = 0.5, idle = 1))
add("resample_nyquist", "resample_stream", list(data = "activity"))
add("resample_5m", "resample_stream", list(data = "segments"), list(res = 5))
add("resample_strava", "resample_stream", list(data = "strava_uniform"), list(res = 20))
add("resample_gaps", "resample_stream", list(data = "fractional"), list(res = 3))
add("resample_simplify", "resample_stream", list(data = "half"), list(res = 5, method = "simplify"))
add("sanitize_kalman", "sanitize_stream", list(data = "activity"))
add("sanitize_kalman_filter", "sanitize_stream", list(data = "spikes"), list(rts = FALSE, sigma_obs = 3, smooth_ele = TRUE))
add("sanitize_drop", "sanitize_stream", list(data = "spikes"), list(action = "drop"))
add("sanitize_interpolate", "sanitize_stream", list(data = "spikes"), list(action = "interpolate", smooth_ele = TRUE))
add("sanitize_none", "sanitize_stream", list(data = "spikes"), list(method = "none"))
add("sanitize_loess", "sanitize_stream", list(data = "half"), list(method = "loess", smooth_ele = TRUE))
add("sanitize_gaussian", "sanitize_stream", list(data = "segments"), list(method = "gaussian", bandwidth = 5))
add("sanitize_savgol", "sanitize_stream", list(data = "segments"), list(method = "savgol", smooth_ele = TRUE))
add("sanitize_pipeline", "sanitize_stream", list(data = "half"), list(method = "pipeline", smooth_ele = TRUE))
add("sanitize_pipeline_spikes", "sanitize_stream", list(data = "spikes"), list(method = "pipeline"))
add("sanitize_no_time", "sanitize_stream", list(data = "no_time"))
add("sanitize_tobler", "sanitize_stream", list(data = "spikes"), list(method = "none", tobler = tobler))
add("summarise", "summarise_stream", list(data = "activity"))
add("summarise_segments", "summarise_stream", list(data = "segments"), list(idle = 1))
add("summarise_by", "summarise_stream", list(data = "strava"), list(by = "id"))
add("summarise_fractal", "summarise_stream", list(data = "half"), list(fractal = TRUE))
add("summarise_route", "summarise_stream", list(data = "route"))
add("fractal", "fractal_stream", list(data = "activity"))
add("fractal_scales", "fractal_stream", list(data = "segments"), list(scales = c(5, 10, 20, 40, 80)))
add("tobler_pinball", "tobler_stream", list(data = "clean"))
add("tobler_binned", "tobler_stream", list(data = "clean"), list(method = "binned", tau = 0.75))
add("tobler_speed", "tobler_speed", list(data = "slopes"), list(params = tobler))
add("compare", "compare_stream", list(a = "half", b = "route"), list(threshold = 10))
add("compare_3d", "compare_stream", list(a = "clean", b = "reference"), list(threshold = 5, dims = 3))
add("detect_forward", "detect_stream", list(data = "activity", route = "route"))
add("detect_reverse", "detect_stream", list(data = "back", route = "route"))
add("detect_two_passes", "detect_stream", list(data = "there_and_back", route = "route"))
add("detect_partial", "detect_stream", list(data = "half", route = "route"), list(min_completion = 0.3))
add("detect_incomplete", "detect_stream", list(data = "half", route = "route"))
add("detect_apart", "detect_stream", list(data = "strava_uniform", route = "route"))
add("locate", "locate_stream", list(data = "clean", reference = "route"))
add("match", "match_stream", list(data = "clean_part", reference = "reference", params = "params"))
add("match_rounds_3d", "match_stream", list(data = "rounds", reference = "reference", params = "params"),
    list(by = "round", dims = 3, lambda = 2, direction = "forward"))
add("dem_bilinear", "ele_correction", list(data = "activity"), list(dem = dem, replace = FALSE))
add("dem_simple", "ele_correction", list(data = "route"), list(dem = dem, extract = "simple"))
add("resample_dem_fine", "resample_dem", args = list(dem = dem, res = 5, method = "bilinear"))
add("resample_dem_near", "resample_dem", args = list(dem = dem, res = 7, method = "near"))
add("resample_dem_mean", "resample_dem", args = list(dem = dem, res = 60, method = "mean"))
add("resample_dem_median", "resample_dem", args = list(dem = dem, res = 90, method = "median"))
add("resample_dem_max", "resample_dem", args = list(dem = dem, res = 60, method = "max"))
add("write", "write_stream", list(data = "activity"), list(name = "Manquehue"))
add("write_route", "write_stream", list(data = "route"))
if (is_dev) {
  add("write_fractional_gpx", "write_stream", list(data = "fractional"), list(name = "Loop <1> & back", desc = "MT-5"))
  add("write_fractional_tcx", "write_stream", list(data = "fractional"), list(name = "Loop <1> & back", format = "tcx"))
  add("write_fractional_kml", "write_stream", list(data = "fractional"), list(desc = "MT-5", format = "kml"))
  add("write_route_kml", "write_stream", list(data = "route"), list(format = "kml"))
  add("summarise_window", "summarise_stream", list(data = "half"), list(window = 30, closed_tol = 100))
  add("copernicus", "ele_correction", list(data = "activity"), list(replace = FALSE))
  add("copernicus_segments", "ele_correction", list(data = "segments"), list(pos_error = 5))
  add("copernicus_direct", "ele_correction", list(data = "route"), list(pos_error = 0))
  add("copernicus_simple", "ele_correction", list(data = "route"), list(pos_error = 0, extract = "simple"))
  add("copernicus_corner", "ele_correction", list(data = "corner"))
  add("copernicus_wider", "ele_correction", list(data = "wider"))
  add("copernicus_harbour", "ele_correction", list(data = "harbour"))
}

# ---- results -------------------------------------------------------------------

manifest = list(r_version = as.character(utils::packageVersion("metrictrails")), cases = list())
for (name in names(cases)) {
  message(name)
  case = cases[[name]]
  dir.create(file.path(golden, name), showWarnings = FALSE)
  args = case$args
  attributes_kept = NULL

  if (case$fun == "read_stream") {
    args$file = extdata(args$file)
  }
  if (!is.null(args$dem)) {
    args$dem = extdata(args$dem)
  }
  if (case$fun == "resample_dem") {
    args$dem = terra::rast(args$dem)
  }
  if (case$fun == "write_stream") {
    format = if (is.null(args$format)) "gpx" else args$format
    args$format = NULL
    args$file = file.path(golden, name, paste0("output.", format))
  }
  data = lapply(case$on, function(input) inputs[[input]])
  if (case$fun == "tobler_speed") {
    data = list(slope = slopes$slope)
  }
  result = suppressWarnings(do.call(case$fun, c(data, args)))

  if (case$fun == "resample_dem") {
    box = terra::ext(result)
    write_json(list(xmin = box$xmin[[1]], xmax = box$xmax[[1]], ymin = box$ymin[[1]], ymax = box$ymax[[1]],
                    nrow = nrow(result), ncol = ncol(result), values = terra::values(result)[, 1]),
               file.path(golden, name, "output.json"))
  } else if (case$fun != "write_stream") {
    if (case$fun == "tobler_speed") {
      result = data.frame(speed = result)
    } else if (case$fun == "fractal_stream") {
      attributes_kept = result[c("dimension", "r_squared")]
      result = result$scaling
    } else if (case$fun == "sanitize_stream") {
      attributes_kept = attr(result, "sanitize_report")
      attributes_kept$counts = as.list(attributes_kept$counts)
    } else if (case$fun == "match_stream") {
      attributes_kept = list(match_report = attr(result, "match_report"))
    } else {
      attributes_kept = attributes(result)[intersect(names(attributes(result)), c("res", "epsg", "diagnosis"))]
    }
    write_table(result, file.path(name, "output"))
    write_json(attributes_kept, file.path(golden, name, "attrs.json"))
  }
  on = lapply(case$on, function(input) paste0("inputs/", input, ".csv"))
  manifest$cases[[name]] = list(fun = case$fun, inputs = on, args = case$args)
}
write_json(manifest, file.path(golden, "manifest.json"))
message(length(cases), " cases of metrictrails ", manifest$r_version)
