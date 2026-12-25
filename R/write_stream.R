#' Write a GNSS stream to a GPX, TCX or KML file
#'
#' @description
#' Writes a stream as a track. The format is taken from the extension of the
#' file. Each value of `segment` becomes a part of the track, and
#' [read_stream()] reads back what was written.
#'
#' @details
#' | format | segment | without time | sensors |
#' |---|---|---|---|
#' | GPX | `trkseg` | written | `hr`, `cad`, `atemp` (Garmin `TrackPointExtension`), `power` |
#' | TCX | `Track` | error: the format requires it | `hr`, `cad`, `power` |
#' | KML | `gx:Track` | `LineString`, without sensors | `hr`, `cad`, `atemp`, `power` |
#'
#' Elevation (`ele`) and time (`timestamp`) are written when present, and
#' missing values are left out. Times keep their milliseconds. Heart rate,
#' cadence and power are written as whole numbers, as the formats require.
#' `speed` and `distance` are not written: they are the device's own, and no
#' longer describe a stream that was sanitised or resampled.
#'
#' @param data A stream with at least `lon` and `lat` (see [uniform_stream()]).
#' @param file Path of the `.gpx`, `.tcx` or `.kml` file to create.
#' @param name Optional track name.
#' @param desc Optional description, such as the resolution of the track and
#'   the source of its elevation.
#'
#' @return `file`, invisibly.
#' @seealso [read_stream()]
#' @export
#'
#' @examples
#' f = system.file("extdata", "gpx_route.gpx", package = "metrictrails")
#' route = read_stream(f)
#' out = tempfile(fileext = ".gpx")
#' write_stream(route, out)
#' nrow(read_stream(out)) == nrow(route)
write_stream = function(data, file, name = NULL, desc = NULL) {
  check_columns(data, c("lon", "lat"), "write_stream")
  ok = !is.na(data$lon) & !is.na(data$lat)
  if (!all(ok)) {
    warning(sum(!ok), " readings have no position and are not written.", call. = FALSE)
    data = data[ok, ]
  }
  format = tolower(sub("^.*\\.", "", basename(file)))
  out = switch(format,
               gpx = gpx_lines(data, name, desc),
               tcx = tcx_lines(data, name, desc),
               kml = kml_lines(data, name, desc),
               stop("write_stream() writes GPX, TCX and KML files.", call. = FALSE))
  writeLines(enc2utf8(out), file, useBytes = TRUE)
  invisible(file)
}

# ---- Shared by the formats ---------------------------------------------------

# decimals of every sensor that is written
SENSOR_DIGITS = c(hr = 0, cad = 0, atemp = 1, power = 0)

xml_escape = function(x) {
  gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE), fixed = TRUE)
}

# <tag>value</tag> for every reading, and nothing where the value is missing
element = function(tag, value) {
  ifelse(is.na(value), "", paste0("<", tag, ">", value, "</", sub(" .*$", "", tag), ">"))
}

# a numeric column as text; NA when the stream does not have it
column_text = function(data, column, digits) {
  v = if (column %in% names(data)) as.numeric(data[[column]]) else rep(NA_real_, nrow(data))
  ifelse(!is.finite(v), NA_character_, sprintf("%.*f", as.integer(digits), v))
}

sensor_text = function(data, column) column_text(data, column, SENSOR_DIGITS[[column]])

# ISO 8601 times in UTC, with milliseconds only when they are not zero
time_text = function(data) {
  if (!"timestamp" %in% names(data)) {
    return(rep(NA_character_, nrow(data)))
  }
  ms = floor(as.numeric(as.POSIXct(data$timestamp)) * 1000 + 0.5)
  whole = format(as.POSIXct(ms %/% 1000, origin = "1970-01-01", tz = "UTC"), "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  text = paste0(whole, ifelse(ms %% 1000 == 0, "", sprintf(".%03.0f", ms %% 1000)), "Z")
  ifelse(is.na(ms), NA_character_, text)
}

# ---- GPX ---------------------------------------------------------------------

gpx_lines = function(data, name, desc) {
  seg = segment_id(data)
  garmin = paste0(element("gpxtpx:atemp", sensor_text(data, "atemp")),
                  element("gpxtpx:hr", sensor_text(data, "hr")),
                  element("gpxtpx:cad", sensor_text(data, "cad")))
  garmin[garmin == ""] = NA
  extensions = paste0(element("power", sensor_text(data, "power")),
                      element("gpxtpx:TrackPointExtension", garmin))
  extensions[extensions == ""] = NA

  # one <trkpt> line per reading
  pt = paste0('      <trkpt lat="', sprintf("%.8f", data$lat), '" lon="', sprintf("%.8f", data$lon), '">',
              element("ele", column_text(data, "ele", 2)), element("time", time_text(data)),
              element("extensions", extensions), "</trkpt>")

  garmin_ns = if (all(is.na(garmin))) "" else ' xmlns:gpxtpx="http://www.garmin.com/xmlschemas/TrackPointExtension/v1"'
  out = c('<?xml version="1.0" encoding="UTF-8"?>',
          paste0('<gpx version="1.1" creator="metrictrails" xmlns="http://www.topografix.com/GPX/1/1"', garmin_ns, ">"),
          "  <trk>")
  if (!is.null(name)) {
    out = c(out, paste0("    <name>", xml_escape(name), "</name>"))
  }
  if (!is.null(desc)) {
    out = c(out, paste0("    <desc>", xml_escape(desc), "</desc>"))
  }
  for (s in unique(seg)) {
    out = c(out, "    <trkseg>", pt[seg == s], "    </trkseg>")
  }
  c(out, "  </trk>", "</gpx>")
}

# ---- TCX ---------------------------------------------------------------------

tcx_lines = function(data, name, desc) {
  time = time_text(data)
  if (anyNA(time)) {
    stop("TCX needs a time in every reading; write the stream as GPX or KML.", call. = FALSE)
  }
  seg = segment_id(data)
  xy = to_metric(data$lon, data$lat, utm_epsg(data$lon, data$lat))
  metres = sum(sqrt(diff_by_segment(xy[, 1], seg)^2 + diff_by_segment(xy[, 2], seg)^2))
  seconds = as.numeric(data$timestamp[nrow(data)]) - as.numeric(data$timestamp[1])

  bpm = element("Value", sensor_text(data, "hr"))
  bpm[bpm == ""] = NA
  watts = element("ns3:Watts", sensor_text(data, "power"))
  watts[watts == ""] = NA
  pt = paste0("          <Trackpoint><Time>", time, "</Time><Position><LatitudeDegrees>", sprintf("%.8f", data$lat),
              "</LatitudeDegrees><LongitudeDegrees>", sprintf("%.8f", data$lon), "</LongitudeDegrees></Position>",
              element("AltitudeMeters", column_text(data, "ele", 2)), element("HeartRateBpm", bpm),
              element("Cadence", sensor_text(data, "cad")),
              element("Extensions", ifelse(is.na(watts), NA, paste0("<ns3:TPX>", watts, "</ns3:TPX>"))),
              "</Trackpoint>")

  out = c('<?xml version="1.0" encoding="UTF-8"?>',
          paste0('<TrainingCenterDatabase xmlns="http://www.garmin.com/xmlschemas/TrainingCenterDatabase/v2"',
                 ' xmlns:ns3="http://www.garmin.com/xmlschemas/ActivityExtension/v2">'),
          "  <Activities>", '    <Activity Sport="Other">', paste0("      <Id>", time[1], "</Id>"),
          paste0('      <Lap StartTime="', time[1], '">'),
          paste0("        <TotalTimeSeconds>", sprintf("%.3f", seconds), "</TotalTimeSeconds>"),
          paste0("        <DistanceMeters>", sprintf("%.2f", metres), "</DistanceMeters>"),
          "        <Calories>0</Calories>", "        <Intensity>Active</Intensity>",
          "        <TriggerMethod>Manual</TriggerMethod>")
  for (s in unique(seg)) {
    out = c(out, "        <Track>", pt[seg == s], "        </Track>")
  }
  out = c(out, "      </Lap>")
  if (!is.null(name) || !is.null(desc)) {
    out = c(out, paste0("      <Notes>", xml_escape(paste(c(name, desc), collapse = ". ")), "</Notes>"))
  }
  c(out, "    </Activity>", "  </Activities>", "</TrainingCenterDatabase>")
}

# ---- KML ---------------------------------------------------------------------

kml_lines = function(data, name, desc) {
  seg = segment_id(data)
  time = time_text(data)
  has_time = !all(is.na(time))
  sensors = if (has_time) Filter(function(column) !all(is.na(sensor_text(data, column))), names(SENSOR_DIGITS)) else NULL
  ele = column_text(data, "ele", 2)
  xyz = function(sep) {
    paste0(sprintf("%.8f", data$lon), sep, sprintf("%.8f", data$lat), ifelse(is.na(ele), "", paste0(sep, ele)))
  }

  out = c('<?xml version="1.0" encoding="UTF-8"?>',
          '<kml xmlns="http://www.opengis.net/kml/2.2" xmlns:gx="http://www.google.com/kml/ext/2.2">',
          "  <Document>")
  if (length(sensors) > 0) {
    out = c(out, '    <Schema id="sensors">',
            paste0('      <gx:SimpleArrayField name="', sensors, '" type="float"/>'), "    </Schema>")
  }
  out = c(out, "    <Placemark>")
  if (!is.null(name)) {
    out = c(out, paste0("      <name>", xml_escape(name), "</name>"))
  }
  if (!is.null(desc)) {
    out = c(out, paste0("      <description>", xml_escape(desc), "</description>"))
  }
  out = c(out, if (has_time) "      <gx:MultiTrack>" else "      <MultiGeometry>")
  for (s in unique(seg)) {
    rows = seg == s
    if (has_time) {
      # an empty <when/> or <gx:value/> keeps the place of a missing value
      out = c(out, "        <gx:Track>", ifelse(is.na(time), "          <when/>", paste0("          <when>", time, "</when>"))[rows],
              paste0("          <gx:coord>", xyz(" "), "</gx:coord>")[rows])
      if (length(sensors) > 0) {
        out = c(out, '          <ExtendedData><SchemaData schemaUrl="#sensors">')
        for (column in sensors) {
          v = sensor_text(data, column)[rows]
          out = c(out, paste0('            <gx:SimpleArrayData name="', column, '">'),
                  ifelse(is.na(v), "              <gx:value/>", paste0("              <gx:value>", v, "</gx:value>")),
                  "            </gx:SimpleArrayData>")
        }
        out = c(out, "          </SchemaData></ExtendedData>")
      }
      out = c(out, "        </gx:Track>")
    } else {
      out = c(out, "        <LineString><coordinates>", paste0("          ", xyz(","))[rows], "        </coordinates></LineString>")
    }
  }
  c(out, if (has_time) "      </gx:MultiTrack>" else "      </MultiGeometry>", "    </Placemark>", "  </Document>", "</kml>")
}
