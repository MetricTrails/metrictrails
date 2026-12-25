#' Read a GNSS stream from a GPX, TCX, KML, KMZ or FIT file
#'
#' @description
#' Reads the track points (or route points) of a file and returns them as a
#' tibble with one row per reading. The format is taken from the extension of
#' the file.
#'
#' Coordinates are returned as `lon` and `lat` (WGS 84 degrees), elevation as
#' `ele` and the time signature as `timestamp` (POSIXct, UTC). Each part of the
#' recording becomes a value of the column `segment`, so that later processing
#' never interpolates across a recording gap. Sensor variables are returned as
#' numeric columns when the file has them.
#'
#' @details
#' | format | track | route | segment |
#' |---|---|---|---|
#' | GPX | `trkpt` | `rtept` | each `trkseg` or `rte` |
#' | TCX | activities | courses | each `Track`, except the first of a new lap, which continues the previous one |
#' | KML, KMZ | `gx:Track` | `LineString` | each `gx:Track` or `LineString` |
#' | FIT | activity records | course records | each FIT file, when several are chained |
#'
#' GPX files are read with [sf::st_read()], and point extensions such as the
#' Garmin `TrackPointExtension` (heart rate, cadence, temperature, power) keep
#' their original tag names (e.g. `hr`, `cad`, `atemp`). The other formats are
#' decoded by the package and use the same names: `hr`, `cad`, `atemp`,
#' `power`, `speed` (m/s) and `distance` (m), the last two as recorded by the
#' device. Readings without a position are left out.
#'
#' A KML `LineString` has no time. The sensors of a `gx:Track` are read when
#' its `SimpleArrayData` use those names, as [write_stream()] does. In a KMZ, the first KML document is read. In
#' a FIT file, the enhanced elevation and speed are used when present, and a
#' truncated file is read up to the damaged point, with a warning.
#'
#' @param file Path to a `.gpx`, `.tcx`, `.kml`, `.kmz` or `.fit` file.
#' @param type Which geometry to read: `"auto"` (track points if present,
#'   otherwise route points), `"track"` or `"route"`.
#'
#' @return A tibble with columns `lon`, `lat`, and, when available, `ele`,
#'   `timestamp`, `segment` and sensor variables.
#' @seealso [uniform_stream()], [write_stream()]
#' @references
#' Garmin. *FIT protocol*. <https://developer.garmin.com/fit/protocol/>
#' @export
#'
#' @examples
#' f = system.file("extdata", "gpx_activity.gpx", package = "metrictrails")
#' stream = read_stream(f)
#' head(stream)
#'
#' f = system.file("extdata", "fit_activity.fit", package = "metrictrails")
#' head(read_stream(f))
read_stream = function(file, type = c("auto", "track", "route")) {
  type = match.arg(type)
  if (!file.exists(file)) {
    stop("File not found: ", file, call. = FALSE)
  }
  format = tolower(sub("^.*\\.", "", basename(file)))
  switch(format,
         gpx = read_gpx(file, type),
         tcx = finish_stream(tcx_points(read_text(file)), type, basename(file)),
         kml = finish_stream(kml_points(read_text(file)), type, basename(file)),
         kmz = finish_stream(kml_points(kmz_text(file)), type, basename(file)),
         fit = finish_stream(fit_points(readBin(file, "raw", file.size(file)), basename(file)),
                             type, basename(file)),
         stop("read_stream() reads GPX, TCX, KML, KMZ and FIT files.", call. = FALSE))
}

# ---- GPX ---------------------------------------------------------------------

read_gpx = function(file, type) {
  layers = tryCatch(sf::st_layers(file), error = function(e) {
    stop(basename(file), " could not be read as GPX: it is empty, damaged or in another format.", call. = FALSE)
  })
  n_features = stats::setNames(layers$features, layers$name)
  n_track = if ("track_points" %in% names(n_features)) n_features[["track_points"]] else 0
  n_route = if ("route_points" %in% names(n_features)) n_features[["route_points"]] else 0

  if (type == "auto") {
    layer = if (n_track > 0) "track_points" else "route_points"
  } else {
    layer = paste0(type, "_points")
  }
  if ((layer == "track_points" && n_track == 0) || (layer == "route_points" && n_route == 0)) {
    stop("No ", sub("_points", "", layer), " points found in ", basename(file),
         " (waypoint-only files are not streams).", call. = FALSE)
  }

  points = sf::st_read(file, layer = layer, quiet = TRUE)

  coords = sf::st_coordinates(points)
  attrs = sf::st_drop_geometry(points)
  stream = tibble::tibble(lon = coords[, "X"], lat = coords[, "Y"])

  if ("ele" %in% names(attrs) && any(!is.na(attrs$ele))) {
    stream$ele = as.numeric(attrs$ele)
  }
  if ("time" %in% names(attrs) && any(!is.na(attrs$time))) {
    stream$timestamp = as.POSIXct(attrs$time, tz = "UTC")
    attr(stream$timestamp, "tzone") = "UTC"
  }

  # GDAL drops the time offsets, and takes a time without one as local
  text = paste(readLines(file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  tag = if (layer == "track_points") "trkpt" else "rtept"
  has_extensions = grepl("<extensions>", text, fixed = TRUE)
  other_times = "timestamp" %in% names(stream) && grepl("<time>[^<]*[^Z<\\s]\\s*</time>", text, perl = TRUE)
  blocks = character(0)
  if (has_extensions || other_times) {
    blocks = regmatches(text, gregexpr(paste0("(?s)<", tag, "[ >].*?(</", tag, ">|/>)"), text, perl = TRUE))[[1]]
  }
  if (other_times && length(blocks) == nrow(stream)) {
    seconds = iso_seconds(xml_value(blocks, "time"))
    known = !is.na(seconds)
    stream$timestamp[known] = as.POSIXct(seconds[known], origin = "1970-01-01", tz = "UTC")
  }

  # one segment per track (or route) and track segment
  if (layer == "track_points") {
    seg_key = paste(attrs$track_fid, attrs$track_seg_id)
  } else {
    seg_key = as.character(attrs$route_fid)
  }
  stream$segment = match(seg_key, unique(seg_key))

  # Point extensions (e.g. Garmin TrackPointExtension) are nested XML that the
  # GDAL GPX driver does not expose, so they are parsed from the file text. The
  # point blocks appear in the same order as the features read by sf.
  if (has_extensions) {
    if (length(blocks) == nrow(stream)) {
      ext = sub("(?s)^.*?<extensions>(.*)</extensions>.*$", "\\1", blocks, perl = TRUE)
      ext[!grepl("<extensions>", blocks, fixed = TRUE)] = ""
      leaves = regmatches(ext, gregexpr("<([A-Za-z0-9_]+:)?[A-Za-z0-9_]+>[^<]*</", ext, perl = TRUE))
      leaf_names = unique(gsub("^<([A-Za-z0-9_]+:)?([A-Za-z0-9_]+)>.*$", "\\2", unlist(leaves)))
      for (leaf in leaf_names) {
        pattern = paste0("<([A-Za-z0-9_]+:)?", leaf, ">([^<]*)</")
        value = rep(NA_character_, length(ext))
        has_leaf = grepl(pattern, ext, perl = TRUE)
        value[has_leaf] = sub(paste0("(?s)^.*?", pattern, ".*$"), "\\2", ext[has_leaf], perl = TRUE)
        value = suppressWarnings(as.numeric(value))
        # extension tags must not collide with the naming convention
        name = leaf
        reserved = c("lon", "lat", "ele", "timestamp", "time", "segment", "lng", "longitude",
                     "latitude", "elevation", "altitude", "alt", "datetime")
        if (tolower(name) %in% reserved || name %in% names(stream)) {
          name = paste0("ext_", leaf)
        }
        if (any(!is.na(value)) && !name %in% names(stream)) {
          stream[[name]] = value
        }
      }
    } else {
      warning("Point extensions could not be aligned with the points and were skipped.", call. = FALSE)
    }
  }

  stream
}

# ---- Shared by the other formats ---------------------------------------------

# Every reader returns a data frame of points with `layer` ("track" or
# "route"), `key` (one value per segment) and the columns below; NA is missing.
SENSORS = c("hr", "cad", "atemp", "power", "speed", "distance")

empty_points = function() {
  cols = c("lon", "lat", "ele", "timestamp", SENSORS)
  out = as.data.frame(stats::setNames(rep(list(numeric(0)), length(cols)), cols))
  cbind(data.frame(layer = character(0), key = integer(0)), out)
}

# from the points of a file to the stream of read_stream()
finish_stream = function(points, type, name) {
  points = points[!is.na(points$lon) & !is.na(points$lat), , drop = FALSE]
  layer = if (type != "auto") type else if (any(points$layer == "track")) "track" else "route"
  points = points[points$layer == layer, , drop = FALSE]
  if (nrow(points) == 0) {
    stop("No ", layer, " points found in ", name,
         " (waypoint-only files are not streams).", call. = FALSE)
  }
  stream = tibble::tibble(lon = points$lon, lat = points$lat)
  if (any(!is.na(points$ele))) {
    stream$ele = points$ele
  }
  if (any(!is.na(points$timestamp))) {
    stream$timestamp = as.POSIXct(points$timestamp, origin = "1970-01-01", tz = "UTC")
  }
  stream$segment = match(points$key, unique(points$key))
  for (column in SENSORS) {
    if (any(!is.na(points[[column]]))) {
      stream[[column]] = points[[column]]
    }
  }
  stream
}

# text of an XML file, without comments; only tags and numbers are read, so
# other characters are replaced and every position is one byte
read_text = function(file) {
  text = paste(readLines(file, warn = FALSE), collapse = "\n")
  text = iconv(text, "latin1", "ASCII", sub = "?")
  gsub("(?s)<!--.*?-->", "", text, perl = TRUE)
}

to_number = function(x) suppressWarnings(as.numeric(trimws(x)))

# ISO 8601 date-times to seconds since the epoch (UTC); NA if invalid
iso_seconds = function(x) {
  pattern = paste0("^(\\d{4}-\\d{2}-\\d{2})[T ](\\d{2}:\\d{2}:\\d{2})(\\.\\d+)?",
                   "(Z|[+-]\\d{2}:?\\d{2})?$")
  x = trimws(x)
  ok = !is.na(x) & grepl(pattern, x, perl = TRUE)
  out = rep(NA_real_, length(x))
  if (!any(ok)) {
    return(out)
  }
  part = function(k) sub(pattern, paste0("\\", k), x[ok], perl = TRUE)
  secs = as.numeric(as.POSIXct(paste(part(1), part(2)), format = "%Y-%m-%d %H:%M:%S", tz = "UTC"))
  fraction = part(3)
  secs = secs + ifelse(fraction == "", 0, suppressWarnings(as.numeric(paste0("0", fraction))))
  zone = sub(":", "", part(4))
  offset = ifelse(zone %in% c("", "Z"), 0,
                  suppressWarnings(as.numeric(substr(zone, 2, 3)) * 3600 + as.numeric(substr(zone, 4, 5)) * 60))
  out[ok] = secs - ifelse(substr(zone, 1, 1) == "-", -1, 1) * offset
  out
}

# opening tags with the given names: position, name and end of each one
xml_tags = function(text, names) {
  pattern = paste0("<(?:[A-Za-z0-9_]+:)?(", paste(names, collapse = "|"), ")(?=[\\s/>])[^>]*>")
  m = gregexpr(pattern, text, perl = TRUE)[[1]]
  if (m[1] == -1) {
    return(data.frame(name = character(0), start = integer(0), end = integer(0)))
  }
  start = as.integer(m)
  first = attr(m, "capture.start")[, 1]
  data.frame(name = substring(text, first, first + attr(m, "capture.length")[, 1] - 1),
             start = start, end = start + attr(m, "match.length") - 1)
}

# text of the first <name> of every block; NA when it is not there
xml_value = function(blocks, name) {
  pattern = paste0("<(?:[A-Za-z0-9_]+:)?", name, "(?:\\s[^>]*)?>\\s*([^<]*)</")
  m = regexpr(pattern, blocks, perl = TRUE)
  first = attr(m, "capture.start")[, 1]
  value = substring(blocks, first, first + attr(m, "capture.length")[, 1] - 1)
  value[m == -1] = NA
  value
}

# ---- TCX ---------------------------------------------------------------------

tcx_points = function(text) {
  tags = xml_tags(text, c("Activity", "Course", "Lap", "Track", "Trackpoint"))
  # a Track starts a segment, unless it is the first one of a lap that follows
  # another lap: laps are marks on a continuous recording, not gaps
  layer = NA_character_
  key = 0L
  new_part = FALSE
  new_lap = FALSE
  layers = rep(NA_character_, nrow(tags))
  keys = integer(nrow(tags))
  for (i in seq_len(nrow(tags))) {
    switch(tags$name[i],
           Activity = { layer = "track"; new_part = TRUE; new_lap = FALSE },
           Course = { layer = "route"; new_part = TRUE; new_lap = FALSE },
           Lap = { new_lap = TRUE },
           Track = {
             if (new_part || !new_lap) key = key + 1L
             new_part = FALSE
             new_lap = FALSE
           })
    layers[i] = layer
    keys[i] = key
  }
  is_point = tags$name == "Trackpoint" & !is.na(layers)
  if (!any(is_point)) {
    return(empty_points())
  }
  stops = c(tags$start[-1] - 1, nchar(text))
  blocks = substring(text, tags$start[is_point], stops[is_point])
  blocks = sub("(?s)</(?:[A-Za-z0-9_]+:)?Trackpoint\\s*>.*$", "", blocks, perl = TRUE)
  heart = sub("(?s)^.*?<(?:[A-Za-z0-9_]+:)?HeartRateBpm", "<HeartRateBpm", blocks, perl = TRUE)
  heart[!grepl("HeartRateBpm", blocks, fixed = TRUE)] = ""
  cadence = to_number(xml_value(blocks, "Cadence"))
  run_cadence = to_number(xml_value(blocks, "RunCadence"))
  data.frame(layer = layers[is_point], key = keys[is_point],
             lon = to_number(xml_value(blocks, "LongitudeDegrees")),
             lat = to_number(xml_value(blocks, "LatitudeDegrees")),
             ele = to_number(xml_value(blocks, "AltitudeMeters")),
             timestamp = iso_seconds(xml_value(blocks, "Time")),
             hr = to_number(xml_value(heart, "Value")),
             cad = ifelse(is.na(cadence), run_cadence, cadence),
             atemp = NA_real_,
             power = to_number(xml_value(blocks, "Watts")),
             speed = to_number(xml_value(blocks, "Speed")),
             distance = to_number(xml_value(blocks, "DistanceMeters")))
}

# ---- KML and KMZ -------------------------------------------------------------

kmz_text = function(file) {
  inside = utils::unzip(file, list = TRUE)$Name
  inside = inside[grepl("\\.kml$", inside, ignore.case = TRUE)]
  if (length(inside) == 0) {
    stop("No KML document found in ", basename(file), ".", call. = FALSE)
  }
  folder = tempfile("kmz")
  on.exit(unlink(folder, recursive = TRUE))
  read_text(utils::unzip(file, files = inside[1], exdir = folder))
}

# the values of one SimpleArrayData of a track; NA when it is not there or does
# not have one value per reading
kml_array = function(block, name, n) {
  start = regexpr(paste0('<(?:[A-Za-z0-9_]+:)?SimpleArrayData[^>]*\\sname="', name, '"[^>]*>'), block, perl = TRUE)
  if (start == -1) {
    return(rep(NA_real_, n))
  }
  block = substring(block, start + attr(start, "match.length"))
  end = regexpr("</(?:[A-Za-z0-9_]+:)?SimpleArrayData", block, perl = TRUE)
  block = substring(block, 1, if (end == -1) nchar(block) else end - 1)
  value = regmatches(block, gregexpr("<(?:[A-Za-z0-9_]+:)?value(?:\\s*/>|>[^<]*)", block, perl = TRUE))[[1]]
  if (length(value) == n) to_number(sub("^[^>]*>", "", value)) else rep(NA_real_, n)
}

kml_points = function(text) {
  text = gsub("(?s)<!\\[CDATA\\[.*?\\]\\]>", "", text, perl = TRUE)
  tags = xml_tags(text, c("Track", "when", "coord", "LineString", "LinearRing", "Point", "coordinates"))
  if (nrow(tags) == 0) {
    return(empty_points())
  }
  # text of every tag, up to the next one
  after = substring(text, tags$end + 1, c(tags$start[-1] - 1, nchar(text)))
  value = trimws(sub("(?s)<.*$", "", after, perl = TRUE))
  is_shape = tags$name %in% c("Track", "LineString", "LinearRing", "Point")
  shape = cumsum(is_shape)
  shapes = tags$name[is_shape]
  shape_start = c(tags$start[is_shape], nchar(text) + 1)
  parts = list()
  for (s in seq_along(shapes)) {
    mine = shape == s
    if (shapes[s] == "Track") {
      layer = "track"
      xyz = strsplit(value[mine & tags$name == "coord"], "\\s+", perl = TRUE)
      time = iso_seconds(value[mine & tags$name == "when"])
      if (length(time) != length(xyz)) {
        time = rep(NA_real_, length(xyz))
      }
    } else if (shapes[s] == "LineString") {
      layer = "route"
      tuples = unlist(strsplit(value[mine & tags$name == "coordinates"], "\\s+", perl = TRUE))
      xyz = strsplit(tuples[tuples != ""], ",", fixed = TRUE)
      time = rep(NA_real_, length(xyz))
    } else {
      next
    }
    if (length(xyz) == 0) {
      next
    }
    coordinate = function(k) to_number(vapply(xyz, function(v) if (length(v) >= k) v[k] else NA_character_, ""))
    part = data.frame(layer = layer, key = s, lon = coordinate(1), lat = coordinate(2), ele = coordinate(3),
                      timestamp = time)
    block = if (layer == "track") substring(text, shape_start[s], shape_start[s + 1] - 1) else ""
    for (column in SENSORS) {
      part[[column]] = kml_array(block, column, nrow(part))
    }
    parts[[length(parts) + 1]] = part
  }
  if (length(parts) == 0) empty_points() else do.call(rbind, parts)
}

# ---- FIT ---------------------------------------------------------------------

# size, sign and invalid value of the FIT base types that hold one number
FIT_TYPES = data.frame(
  type = c(0, 1, 2, 3, 4, 5, 6, 10, 11, 12),
  size = c(1, 1, 1, 2, 2, 4, 4, 1, 2, 4),
  signed = c(FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
  invalid = c(255, 127, 255, 32767, 65535, 2147483647, 4294967295, 0, 0, 0))

# fields of the record message (global number 20) and how to scale them
FIT_FIELDS = data.frame(
  column = c("lat", "lon", "altitude", "hr", "cad", "distance", "speed", "power", "atemp",
             "enhanced_speed", "enhanced_altitude", "timestamp"),
  field = c(0, 1, 2, 3, 4, 5, 6, 7, 13, 73, 78, 253),
  scale = c(1, 1, 5, 1, 1, 100, 1000, 1, 1, 1000, 5, 1),
  offset = c(0, 0, 500, 0, 0, 0, 0, 0, 0, 0, 500, 0))

FIT_EPOCH = 631065600 # 1989-12-31T00:00:00Z

# numbers of `size` bytes that start at the positions `at` (1-based)
fit_number = function(bytes, at, size, big_endian) {
  value = numeric(length(at))
  for (k in seq_len(size)) {
    power = if (big_endian) size - k else k - 1
    value = value + bytes[at + k - 1] * 256^power
  }
  value
}

# one field of the messages that start at `at`; NA when it is absent or invalid
fit_field = function(bytes, at, definition, field) {
  hit = which(definition$field == field)[1]
  if (is.na(hit)) {
    return(rep(NA_real_, length(at)))
  }
  type = FIT_TYPES[match(bitwAnd(definition$type[hit], 31L), FIT_TYPES$type), ]
  if (is.na(type$size) || type$size != definition$size[hit]) {
    return(rep(NA_real_, length(at)))
  }
  value = fit_number(bytes, at + definition$offset[hit], type$size, definition$big_endian)
  if (type$signed) {
    value = ifelse(value >= 2^(8 * type$size - 1), value - 2^(8 * type$size), value)
  }
  value[value == type$invalid] = NA
  value
}

fit_points = function(raw, name) {
  bytes = as.integer(raw)
  total = length(bytes)
  is_header = function(at) {
    at + 11 <= total && bytes[at] >= 12 && identical(bytes[at + 8:11], c(46L, 70L, 73L, 84L)) # ".FIT"
  }
  if (!is_header(1)) {
    stop(name, " is not a valid FIT file.", call. = FALSE)
  }
  parts = list()
  damaged = FALSE
  start = 1
  key = 0L
  while (is_header(start)) {
    key = key + 1L
    first = start + bytes[start]
    last = first + fit_number(bytes, start + 4, 4, FALSE) - 1
    messages = fit_messages(bytes, first, min(last, total))
    damaged = damaged || messages$damaged || last > total
    layer = if (messages$course) "route" else "track"
    for (definition in messages$definitions) {
      if (definition$global != 20 || length(definition$at) == 0) {
        next
      }
      values = lapply(seq_len(nrow(FIT_FIELDS)), function(k) {
        fit_field(bytes, definition$at, definition, FIT_FIELDS$field[k]) / FIT_FIELDS$scale[k] -
          FIT_FIELDS$offset[k]
      })
      names(values) = FIT_FIELDS$column
      time = ifelse(is.na(definition$time), values$timestamp, definition$time)
      time[!is.na(time) & time < 268435456] = NA # seconds since power-up, not a date
      parts[[length(parts) + 1]] = data.frame(
        at = definition$at, layer = layer, key = key,
        lon = values$lon * 180 / 2147483648, lat = values$lat * 180 / 2147483648,
        ele = ifelse(is.na(values$enhanced_altitude), values$altitude, values$enhanced_altitude),
        timestamp = time + FIT_EPOCH, hr = values$hr, cad = values$cad, atemp = values$atemp,
        power = values$power,
        speed = ifelse(is.na(values$enhanced_speed), values$speed, values$enhanced_speed),
        distance = values$distance)
    }
    start = last + 3 # two bytes of checksum
  }
  if (damaged) {
    warning(name, " is damaged or truncated; the readings before that point are kept.", call. = FALSE)
  }
  if (length(parts) == 0) {
    return(empty_points())
  }
  points = do.call(rbind, parts)
  points = points[order(points$at), , drop = FALSE]
  points$at = NULL
  points
}

# Walks the messages of a FIT file: every definition with the position of its
# data messages, and their time when the header carries a compressed one.
fit_messages = function(bytes, first, last) {
  definitions = list()
  current = rep(NA_integer_, 16) # definition in use by local message type
  at_list = list()
  time_list = list()
  counts = integer(0)
  course = FALSE
  damaged = FALSE
  clock = NA_real_ # last timestamp, base of the compressed ones
  i = first
  while (i <= last) {
    header = bytes[i]
    compressed = header >= 128
    if (!compressed && bitwAnd(header, 64L) > 0) {
      # definition message
      if (i + 5 > last) { damaged = TRUE; break }
      big_endian = bytes[i + 2] == 1
      n_fields = bytes[i + 5]
      end = i + 5 + 3 * n_fields
      n_developer = 0
      if (bitwAnd(header, 32L) > 0) {
        if (end + 1 > last) { damaged = TRUE; break }
        n_developer = bytes[end + 1]
      }
      stop_at = end + (if (bitwAnd(header, 32L) > 0) 1 + 3 * n_developer else 0)
      if (stop_at > last) { damaged = TRUE; break }
      where = i + 6 + 3 * (seq_len(n_fields) - 1)
      size = bytes[where + 1]
      developer = if (n_developer > 0) sum(bytes[end + 1 + 3 * (seq_len(n_developer) - 1) + 2]) else 0
      id = length(definitions) + 1L
      definitions[[id]] = list(
        global = fit_number(bytes, i + 3, 2, big_endian), big_endian = big_endian,
        field = bytes[where], size = size, type = bytes[where + 2],
        offset = cumsum(c(0, size))[seq_len(n_fields)], length = sum(size) + developer)
      at_list[[id]] = numeric(256)
      time_list[[id]] = numeric(256)
      counts[id] = 0L
      current[bitwAnd(header, 15L) + 1] = id
      i = stop_at + 1
      next
    }
    local = if (compressed) bitwAnd(header, 96L) %/% 32 else bitwAnd(header, 15L)
    id = current[local + 1]
    if (is.na(id)) { damaged = TRUE; break }
    definition = definitions[[id]]
    at = i + 1
    if (at + definition$length - 1 > last) { damaged = TRUE; break }
    time = NA_real_
    if (compressed) {
      if (!is.na(clock)) {
        step = bitwAnd(header, 31L)
        clock = clock + (step - clock %% 32) %% 32
        time = clock
      }
    } else if (253 %in% definition$field) {
      value = fit_field(bytes, at, definition, 253)
      if (!is.na(value)) clock = value
    }
    if (definition$global == 0) {
      course = course || identical(fit_field(bytes, at, definition, 0), 6)
    }
    if (definition$global == 20) {
      n = counts[id] + 1L
      if (n > length(at_list[[id]])) {
        length(at_list[[id]]) = 2 * n
        length(time_list[[id]]) = 2 * n
      }
      at_list[[id]][n] = at
      time_list[[id]][n] = time
      counts[id] = n
    }
    i = at + definition$length
  }
  for (id in seq_along(definitions)) {
    definitions[[id]]$at = at_list[[id]][seq_len(counts[id])]
    definitions[[id]]$time = time_list[[id]][seq_len(counts[id])]
  }
  list(definitions = definitions, course = course, damaged = damaged)
}
