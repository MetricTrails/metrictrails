test_that("read_stream reads tracks, routes and extensions", {
  act = read_stream(activity_file)
  expect_s3_class(act, "tbl_df")
  expect_equal(nrow(act), 2510)
  expect_true(all(c("lon", "lat", "ele", "timestamp", "segment", "hr", "cad", "atemp") %in% names(act)))
  expect_equal(act$hr[1], 106)
  expect_s3_class(act$timestamp, "POSIXct")

  route = read_stream(route_file)
  expect_equal(nrow(route), 410)
  expect_false("timestamp" %in% names(route))
})

test_that("read_stream rejects other formats and waypoint-only files", {
  expect_error(read_stream("missing.gpx"), "not found")
  tmp = tempfile(fileext = ".csv")
  writeLines("lon,lat", tmp)
  expect_error(read_stream(tmp), "GPX, TCX, KML, KMZ and FIT")

  wpt = tempfile(fileext = ".gpx")
  writeLines(c('<?xml version="1.0"?>',
               '<gpx version="1.1" creator="test" xmlns="http://www.topografix.com/GPX/1/1">',
               '<wpt lat="-33.4" lon="-70.5"><name>a</name></wpt>', '</gpx>'), wpt)
  expect_error(read_stream(wpt), "waypoint")
})

example_file = function(name) system.file("extdata", name, package = "metrictrails")

test_that("the same loop reads the same from GPX, FIT and TCX", {
  gpx = read_stream(activity_file)
  fit = read_stream(example_file("fit_activity.fit"))
  tcx = read_stream(example_file("tcx_activity.tcx"))
  expect_equal(names(fit), c("lon", "lat", "ele", "timestamp", "segment", "hr", "cad", "atemp"))
  for (s in list(fit, tcx)) {
    expect_equal(nrow(s), nrow(gpx))
    expect_equal(as.numeric(s$timestamp), as.numeric(gpx$timestamp))
  }
  offset = function(s) max(abs(s$lon - gpx$lon), abs(s$lat - gpx$lat))
  expect_lt(offset(fit), 1e-7)
  expect_lt(offset(tcx), 1e-4) # exported by another platform, which moved some points
  for (column in c("ele", "hr", "cad", "atemp")) {
    expect_lt(max(abs(fit[[column]] - gpx[[column]])), 0.101) # FIT stores elevation every 0.2 m
  }
})

test_that("KML and KMZ lines are read as routes without time", {
  kml = read_stream(example_file("kml_route.kml"))
  kmz = read_stream(example_file("kmz_route.kmz"))
  expect_equal(names(kml), c("lon", "lat", "ele", "segment"))
  expect_equal(nrow(kmz), 410)
  expect_error(read_stream(example_file("kml_route.kml"), type = "track"), "No track points")
})

test_that("KML tracks keep their time; polygons and points are ignored", {
  f = tempfile(fileext = ".kml")
  writeLines(c('<kml xmlns:gx="http://www.google.com/kml/ext/2.2"><Document><name>\u00d1u\u00f1oa</name>',
               '<Placemark><Point><coordinates>1,1,0</coordinates></Point></Placemark>',
               '<Placemark><Polygon><outerBoundaryIs><LinearRing><coordinates>2,2 3,3 2,2</coordinates></LinearRing></outerBoundaryIs></Polygon></Placemark>',
               '<gx:Track><when>2024-01-01T10:00:00Z</when><when>2024-01-01T12:00:05.500+02:00</when>',
               '<gx:coord>-70.5 -33.4 800</gx:coord><gx:coord>-70.6 -33.5 805.5</gx:coord></gx:Track>',
               '<gx:Track><when>2024-01-01T11:00:00Z</when><gx:coord>-70.7 -33.6</gx:coord></gx:Track>',
               '<LineString><coordinates>4,4 5,5</coordinates></LineString></Document></kml>'), f)
  s = read_stream(f)
  expect_equal(s$lon, c(-70.5, -70.6, -70.7))
  expect_equal(s$ele, c(800, 805.5, NA))
  expect_equal(as.numeric(s$timestamp - s$timestamp[1], units = "secs"), c(0, 5.5, 3600))
  expect_equal(s$segment, c(1, 1, 2))
  expect_equal(read_stream(f, type = "route")$lon, c(4, 5))
})

test_that("a new TCX lap continues the segment and a pause starts another", {
  point = function(lon, extra = "") paste0(
    "<Trackpoint><Time>2024-01-01T10:00:0", lon, "Z</Time><Position><LatitudeDegrees>-33.4</LatitudeDegrees>",
    "<LongitudeDegrees>", lon, "</LongitudeDegrees></Position>", extra, "</Trackpoint>")
  sensors = paste0("<DistanceMeters>12.5</DistanceMeters><HeartRateBpm><Value>120</Value></HeartRateBpm>",
                   "<Extensions><ns3:TPX><ns3:Speed>2.5</ns3:Speed><ns3:RunCadence>85</ns3:RunCadence>",
                   "<ns3:Watts>210</ns3:Watts></ns3:TPX></Extensions>")
  f = tempfile(fileext = ".tcx")
  writeLines(c("<TrainingCenterDatabase><Activities><Activity Sport=\"Running\"><Lap StartTime=\"x\"><Track>",
               point(1, sensors), point(2), "<Trackpoint><Time>2024-01-01T10:00:02Z</Time></Trackpoint>",
               "</Track><Track>", point(3), "</Track></Lap><Lap><Track>", point(4),
               "</Track></Lap></Activity></Activities></TrainingCenterDatabase>"), f)
  s = read_stream(f)
  expect_equal(s$lon, 1:4)
  expect_equal(s$segment, c(1, 1, 2, 2))
  expect_equal(unlist(s[1, c("hr", "cad", "power", "speed", "distance")], use.names = FALSE),
               c(120, 85, 210, 2.5, 12.5))
  expect_true(is.na(s$hr[2]))
})

test_that("FIT files with big-endian numbers and compressed times are read", {
  number = function(x, size) as.raw((x %/% 256^((size - 1):0)) %% 256)
  semicircles = function(x) number((round(x * 2147483648 / 180)) %% 2^32, 4)
  definition = c(as.raw(c(0x40, 0, 1, 0, 20, 4, 253, 4, 0x86, 0, 4, 0x85, 1, 4, 0x85, 3, 1, 2)),
                 as.raw(c(0x41, 0, 1, 0, 20, 3, 0, 4, 0x85, 1, 4, 0x85, 3, 1, 2)))
  body = c(definition,
           as.raw(0), number(1000000030, 4), semicircles(-33.4), semicircles(-70.5), as.raw(140),
           as.raw(128 + 32 + 1000000031 %% 32), semicircles(-33.5), semicircles(-70.6), as.raw(255),
           as.raw(128 + 32 + 1000000035 %% 32), semicircles(-33.6), semicircles(-70.7), as.raw(142))
  file_bytes = function(size) c(as.raw(c(12, 16, 0, 0)), rev(number(size, 4)), charToRaw(".FIT"), body, as.raw(c(0, 0)))
  f = tempfile(fileext = ".fit")
  writeBin(file_bytes(length(body)), f)
  s = read_stream(f)
  expect_equal(s$lat, c(-33.4, -33.5, -33.6), tolerance = 1e-7)
  expect_equal(as.numeric(s$timestamp) - 631065600, 1000000000 + c(30, 31, 35))
  expect_equal(s$hr, c(140, NA, 142))

  writeBin(head(file_bytes(length(body)), -5), f)
  expect_warning(cut <- read_stream(f), "damaged or truncated")
  expect_equal(nrow(cut), 2)
  writeLines("not a FIT file, only text", f)
  expect_error(read_stream(f), "not a valid FIT")
})

test_that("write_stream round-trips coordinates, elevation, time and segments", {
  act = read_stream(activity_file)
  act$segment[1001:2510] = 2L
  out = tempfile(fileext = ".gpx")
  write_stream(act, out, name = "test")
  back = read_stream(out)
  expect_equal(nrow(back), nrow(act))
  expect_equal(back$lon, act$lon, tolerance = 1e-7)
  expect_equal(back$ele, act$ele, tolerance = 0.01)
  expect_equal(as.numeric(back$timestamp), as.numeric(act$timestamp))
  expect_equal(back$segment, act$segment)
})

test_that("uniform_stream applies the naming convention", {
  df = data.frame(Latitude = c(-33.40, -33.41), Longitude = c(-70.50, -70.51),
                  Altitude = c(800, 805), moving_time = c(0, 5), platform = c("a", "b"),
                  Time = c("2024-01-01T10:00:00Z", "2024-01-01T10:00:05Z"))
  u = uniform_stream(df)
  expect_equal(names(u)[1:5], c("lon", "lat", "ele", "timestamp", "time"))
  expect_true(all(c("moving_time", "platform") %in% names(u)))
  expect_equal(u$time, c(0, 5))

  s = uniform_stream(strava_streams)
  expect_equal(names(s)[1:4], c("lon", "lat", "ele", "time"))
  expect_error(uniform_stream(data.frame(lat = 1, latitude = 2, lon = 3)), "Several columns")
  expect_error(uniform_stream(data.frame(a = 1)), "needs column")
})

test_that("uniform_stream drops a constant time", {
  df = data.frame(lat = c(-33.40, -33.41, -33.42), lon = c(-70.50, -70.51, -70.52),
                  time = rep("2024-01-01T10:00:00Z", 3))
  expect_warning(u <- uniform_stream(df), "route without time")
  expect_false(any(c("time", "timestamp") %in% names(u)))
})

test_that("write_stream round-trips position, time, elevation and sensors in every format", {
  act = read_stream(activity_file)
  act$segment[1001:2510] = 2L
  act$timestamp = act$timestamp + 0.25
  act$power = 200 + seq_len(nrow(act)) %% 50
  act$hr[5] = NA
  act$ele[7] = NA
  sensors = list(gpx = c("hr", "cad", "atemp", "power"), tcx = c("hr", "cad", "power"),
                 kml = c("hr", "cad", "atemp", "power"))
  for (format in names(sensors)) {
    out = tempfile(fileext = paste0(".", format))
    write_stream(act, out, name = "\u00d1u\u00f1oa <1> & back", desc = "MT-5")
    expect_silent(back <- read_stream(out, type = "track"))
    expect_setequal(names(back), c("lon", "lat", "ele", "timestamp", "segment", sensors[[format]]))
    expect_lt(max(abs(back$lon - act$lon), abs(back$lat - act$lat)), 1e-8)
    expect_lt(max(abs(as.numeric(back$timestamp) - as.numeric(act$timestamp))), 0.001)
    expect_equal(back$segment, act$segment)
    expect_equal(which(is.na(back$ele)), 7)
    expect_lt(max(abs(back$ele - act$ele), na.rm = TRUE), 0.0051)
    expect_equal(which(is.na(back$hr)), 5)
    for (column in sensors[[format]]) {
      expect_equal(back[[column]], act[[column]], tolerance = 1e-6)
    }
    # the file is well-formed XML and carries the name
    xml = paste(readLines(out, encoding = "UTF-8"), collapse = "\n")
    expect_match(xml, "\u00d1u\u00f1oa &lt;1&gt; &amp; back", fixed = TRUE)
  }
})

test_that("write_stream without time writes a KML line, and refuses TCX", {
  route = read_stream(route_file)
  out = tempfile(fileext = ".kml")
  write_stream(route, out)
  back = read_stream(out)
  expect_equal(nrow(back), nrow(route))
  expect_equal(back$ele, route$ele, tolerance = 1e-5)
  expect_error(write_stream(route, tempfile(fileext = ".tcx")), "TCX needs a time")
  expect_error(write_stream(route, tempfile(fileext = ".fit")), "GPX, TCX and KML")
})

test_that("GPX times keep their offset, and are UTC without one, in any time zone", {
  f = tempfile(fileext = ".gpx")
  time = c("2024-01-01T10:00:00Z", "2024-01-01T12:00:05+02:00", "2024-01-01T10:00:10")
  writeLines(c('<?xml version="1.0"?>', '<gpx version="1.1" creator="test" xmlns="http://www.topografix.com/GPX/1/1"><trk><trkseg>',
               paste0('<trkpt lat="-33.4" lon="-70.', 1:3, '"><time>', time, "</time></trkpt>"), "</trkseg></trk></gpx>"), f)
  old = Sys.getenv("TZ", NA)
  on.exit(if (is.na(old)) Sys.unsetenv("TZ") else Sys.setenv(TZ = old))
  for (zone in c("UTC", "America/Santiago", "Australia/Sydney")) {
    Sys.setenv(TZ = zone)
    expect_equal(as.numeric(read_stream(f)$timestamp), as.numeric(as.POSIXct("2024-01-01 10:00:00", tz = "UTC")) + c(0, 5, 10))
  }
})

test_that("read_stream names a GPX file that cannot be read", {
  f = tempfile(fileext = ".gpx")
  file.create(f)
  expect_error(read_stream(f), basename(f), fixed = TRUE)
})

test_that("uniform_stream reads factors and time offsets", {
  df = data.frame(lon = factor(c("-70.5", "-70.6")), lat = factor(c("-33.4", "-33.5")), ele = factor(c("800", "700")),
                  time = factor(c("2024-01-01T10:00:00+02:00", "2024-01-01T08:00:05Z")))
  u = uniform_stream(df)
  expect_equal(u$lon, c(-70.5, -70.6))
  expect_equal(u$ele, c(800, 700))
  expect_equal(format(u$timestamp, "%H:%M:%S"), c("08:00:00", "08:00:05"))
})

test_that("write_stream leaves out readings without a position", {
  s = read_stream(route_file)[1:5, ]
  s$lon[3] = NA
  for (format in c(".gpx", ".kml")) {
    f = tempfile(fileext = format)
    expect_warning(write_stream(s, f), "1 readings")
    expect_equal(read_stream(f)$lon, s$lon[-3], tolerance = 1e-9)
  }
})
