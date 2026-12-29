# The geolocation check on synthetic scenes of known displacement (see helper-geo.R)

quiet <- function(x) suppressWarnings(suppressMessages(x))
status <- function(r, f) r$geo_status[match(f, r$file)]
offsets <- function(r, f) as.numeric(unlist(r[r$file == f, c("geo_dx", "geo_dy")]))
in_files <- function(r, f) { g <- as.data.frame(r)[match(f, r$file), ]; rownames(g) <- names(f); g }
t2 <- function(date, ...) geo_name("LT05", "T2", date, ...)
t1 <- function(date, ...) geo_name("LT05", "T1", date, ...)
# correlation of the near infrared of an image with the ground, over the pixels `inside`
agrees <- function(file, world, inside = seq_len(nrow(world))) {
  stats::cor(as.vector(geo_read(file)$x[inside, inside]), as.vector(world[inside, inside]))
}

test_that("the place of a pattern is found, to a part of a pixel", {
  w <- geo_world()
  fr <- geo_frame(w$n, w$n, 46)
  see <- function(...) {
    x <- geo_view(w, "summer", ...)
    list(x = x, ok = x > -1, cloud = x > 9, tex = geo_texture(x, x > -1))
  }
  R <- geo_fft(see()$tex, fr)
  for (d in list(c(0, 0), c(5, -12), c(-40, 33), c(1.3, 0.4))) {
    p <- geo_best(geo_match(R, geo_scene_fft(see(dx = d[1], dy = d[2]), fr), fr))
    expect_equal(c(p$dx, p$dy), round(d))
    expect_lt(max(abs(c(p$x, p$y) - d)), 0.1)
    expect_gt(p$z, 12)
    expect_lt(p$z2, 6.5)
    expect_equal(geo_status(p), if (max(abs(d)) > 3) "displaced" else "in place")
  }
  # a mirror image matches nowhere
  S <- see()
  for (v in c("x", "ok", "cloud", "tex")) S[[v]] <- S[[v]][, w$n:1]
  expect_equal(geo_status(geo_best(geo_match(R, geo_scene_fft(S, fr), fr))), "no place")
})

test_that("scenes of all kinds are put in place, and what cannot be placed is set aside", {
  w <- geo_world()
  n <- w$n
  gaps <- outer(1:n, 1:n, function(r, k) (r + round(k / 8)) %% 16 < 4)       # Landsat 7 without its line corrector
  part <- outer(1:n, 1:n, function(r, k) r + k > 1.15 * n)                  # cloud over a third of the area
  all <- matrix(TRUE, n, n)
  f <- c(fine = t2("1990-07-12"), small = t2("1991-07-10"), half = t1("1992-07-14"), far = t2("1993-07-09"),
         snow = t2("1994-04-21"), etm = geo_name("LE07", "T2", "2004-07-11"), edge = t2("1995-07-11"),
         other = t2("1996-07-12"), cloudy = t2("1997-07-15"), t1 = t1("1998-07-15"),
         oli = geo_name("LC08", "T2", "2020-07-10"), late = geo_name("LC08", "T1", "2021-07-10"))
  scene <- function(k, ..., season = "summer") list(file = f[[k]], season = season, ...)
  s <- geo_site(w, list(
    scene("fine"), scene("small", dx = 2, dy = -1), scene("half", dx = 0.5),
    scene("far", dx = -17, dy = 30, cloud = part),
    scene("snow", season = "winter", dx = 11, dy = 6, snow = TRUE, haze = 0.4),
    scene("etm", dx = 6, empty = gaps), scene("edge", dx = 70, dy = 12),
    scene("other", nir = 0.28 + 0.03 * smooth_field(n, 1, 77)),             # another place
    scene("cloudy", cloud = all), scene("t1", cloud = all), scene("oli", cloud = all),
    scene("late", dx = 0.3, dy = -0.2)))
  img <- function(k) file.path(s$img, f[[k]])
  before <- geo_read(img("fine"))$x
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))

  expect_message(r <- locate_landsat(NULL, s$site, s$base), "references from 11 scenes")
  expect_equal(unname(status(r, f[c("fine", "small", "half", "late")])), rep("in place", 4))
  expect_equal(unname(status(r, f[c("far", "snow", "etm", "edge")])), rep("relocated", 4))
  expect_equal(unname(status(r, f[c("t1", "oli")])), rep("unverified", 2))  # Tier 1 and Landsat 8 are kept

  # those without a place are set aside, and the tables tell
  lost <- c(f[["other"]], f[["cloudy"]])
  expect_setequal(list.files(s$aside), c(lost, "scenes.csv"))
  expect_equal(read.csv(file.path(s$aside, "scenes.csv"))$file, lost)       # the clearest first
  expect_false(any(lost %in% r$file))
  expect_true(all(file.exists(file.path(s$img, r$file))))
  rej <- read.csv(file.path(s$img, "lss_rejected.csv"))
  expect_setequal(rej$file, lost)
  expect_equal(unique(rej$reason), "geolocation")

  # offsets: moved in all, and what is left
  expect_equal(offsets(r, f[["far"]]), c(-17, 30))
  expect_equal(offsets(r, f[["edge"]]), c(70, 12))
  expect_equal(offsets(r, f[["small"]]), c(2, -1))
  expect_equal(offsets(r, f[["half"]]), c(0, 0))
  g <- in_files(r, f)
  expect_lt(max(abs(c(g["half", "geo_x"], g["late", "geo_x"], g["late", "geo_y"]) - c(0.5, 0.3, -0.2))), 0.08)

  # what the files show now
  truth <- geo_view(w, "summer")
  for (k in c("small", "edge")) expect_gt(agrees(img(k), truth, 5:(n - 5)), 0.98)
  expect_gt(agrees(img("snow"), geo_view(w, "winter"), 5:(n - 5)), 0.95)
  expect_equal(geo_read(img("fine"))$x, before)                             # untouched
  q <- terra::values(terra::rast(img("small"))[["QA_PIXEL"]])
  expect_equal(sum(q == 1), n * n - (n - 2) * (n - 1))                      # the edge that the move left empty

  # changed images lose their classification, the others keep it
  has <- vapply(f, function(x) file.exists(file.path(s$cls, x)), NA)
  expect_setequal(names(f)[has], c("fine", "half", "late", "t1", "oli"))
  log <- read.csv(s$log)
  expect_true(all(f %in% log$file))
  expect_equal(log$action[log$file == f[["far"]]], "downloaded again")
  expect_equal(unlist(log[log$file == f[["edge"]], c("found_dx", "found_dy")], use.names = FALSE), c(70, 12))
  expect_false(dir.exists(file.path(s$img, "geolocation_tmp")))

  # a second run has nothing to do; a new scene is the only one checked
  t0 <- file.mtime(list.files(s$img, "tif$", full.names = TRUE))
  expect_message(locate_landsat(r, s$site, s$base), "No scenes to check")
  new <- t2("1999-07-12")
  geo_image(file.path(s$img, new), geo_view(w, "summer", dx = 9, dy = 9), seed = 50)
  s$cases <- c(s$cases, list(list(file = new, season = "summer", dx = 9, dy = 9)))
  quiet(search_image_df(s$site, s$base))
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))
  expect_message(r2 <- locate_landsat(NULL, s$site, s$base), "Finding the place of 1 of 23")
  expect_equal(status(r2, new), "relocated")
  expect_equal(file.mtime(file.path(s$img, r$file)), t0)
  expect_equal(nrow(read.csv(s$log)), nrow(log) + 1)

  # after a look by eye: one of the scenes is taken back and stays, also after a further run
  quiet(r3 <- locate_landsat(data.frame(file = f[["cloudy"]]), s$site, s$base, set_aside = FALSE))
  expect_equal(status(r3, f[["cloudy"]]), "unverified")
  expect_true(file.exists(img("cloudy")))
  expect_equal(list.files(s$aside, "tif$"), f[["other"]])
  quiet(r4 <- locate_landsat(NULL, s$site, s$base))
  expect_true(f[["cloudy"]] %in% r4$file)
  expect_equal(read.csv(file.path(s$img, "lss_rejected.csv"))$file, f[["other"]])
  # all of them
  quiet(r5 <- locate_landsat(NULL, s$site, s$base, set_aside = FALSE))
  expect_equal(status(r5, f[["other"]]), "unverified")
  expect_equal(list.files(s$aside), character(0))
})

test_that("without a connection displaced scenes are moved in their file and downloaded at the next run", {
  w <- geo_world()
  f <- t2(c("1990-07-12", "1991-07-12"))
  s <- geo_site(w, list(list(file = f[1], season = "summer", dx = 20, dy = -8),
                        list(file = f[2], season = "summer", dx = -13, dy = 5)))
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s, fail = f[1]))
  quiet(r <- locate_landsat(NULL, s$site, s$base))
  expect_equal(status(r, f), rep("relocated", 2))
  expect_equal(r$geo_dx[match(f, r$file)], c(20, -13))
  expect_gt(r$fill_proportion[r$file == f[1]], 0.15)                        # moved in the file: an empty strip
  expect_equal(r$fill_proportion[r$file == f[2]], 0)
  expect_gt(agrees(file.path(s$img, f[1]), geo_view(w, "summer"), 10:(w$n - 25)), 0.98)
  action <- function() { x <- read.csv(s$log); x$action[x$file == f[1]] }
  expect_match(action(), "download failed")

  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))
  expect_message(r <- locate_landsat(NULL, s$site, s$base), "Finding the place of 1 of 12")
  expect_equal(r$fill_proportion[r$file == f[1]], 0)
  expect_equal(offsets(r, f[1]), c(20, -8))
  expect_equal(action(), "downloaded again")
  expect_message(locate_landsat(NULL, s$site, s$base), "No scenes to check")
})

test_that("no download is tried when the archive does not answer", {
  w <- geo_world()
  f <- t2(c("1990-07-12", "1991-07-12"))
  s <- geo_site(w, list(list(file = f[1], season = "summer", dx = 20, dy = -8),
                        list(file = f[2], season = "summer", dx = -13, dy = 5)))
  tried <- 0
  local_mocked_bindings(archive_reachable = function() FALSE,
                        fetch_scene = function(...) { tried <<- tried + 1; stop("no connection") })
  expect_message(r <- locate_landsat(NULL, s$site, s$base), "archive cannot be reached")
  expect_equal(tried, 0)
  expect_equal(status(r, f), rep("relocated", 2))
  expect_equal(r$geo_dx[match(f, r$file)], c(20, -13))
  expect_match(read.csv(s$log)$action[match(f, read.csv(s$log)$file)], "not downloaded")
  # still no connection: the scenes wait on, as they are
  quiet(r <- locate_landsat(NULL, s$site, s$base))
  expect_equal(status(r, f), rep("relocated", 2)); expect_equal(r$geo_dx[match(f, r$file)], c(20, -13))
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))
  expect_message(r <- locate_landsat(NULL, s$site, s$base), "Finding the place of 2 of 12")
  expect_equal(r$fill_proportion[match(f, r$file)], c(0, 0))
  expect_equal(r$geo_dx[match(f, r$file)], c(20, -13))
})

test_that("a missing terrain correction is found and added", {
  w <- geo_world(n = 200)
  g <- relief_shift(193, 21.0, 68.5)                                        # pixels per metre of elevation
  expect_gt(abs(g[["east"]]) * 1000, 2)
  f <- t2(c("1990-07-12", "1991-07-12", "1992-07-12"), path = "193")
  s <- geo_site(w, list(list(file = f[1], season = "summer", relief = g),
                        list(file = f[2], season = "summer", relief = g, dx = 12, dy = 7),
                        list(file = f[3], season = "summer")))
  at <- geo_grid(file.path(s$img, f[1]))
  expect_equal(unname(relief_shift(193, at$lon, at$lat)), unname(g), tolerance = 0.1)
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))
  quiet(r <- locate_landsat(NULL, s$site, s$base))
  m <- match(f, r$file)
  expect_equal(r$geo_status[m], c("in place", "relocated", "in place"))
  expect_equal(r$geo_terrain[m], c(TRUE, TRUE, FALSE))
  expect_true(all(r$geo_parts[m] < 1))

  truth <- geo_view(w, "summer")
  i <- 8:190
  expect_lt(stats::cor(as.vector(geo_view(w, "summer", relief = g)[i, i]), as.vector(truth[i, i])), 0.75)
  for (k in 1:2) expect_gt(agrees(file.path(s$img, f[k]), truth, i), 0.88)
  expect_gt(agrees(file.path(s$img, f[3]), truth, i), 0.98)

  # checked again, nothing more is changed and the information stays
  t0 <- file.mtime(file.path(s$img, f))
  quiet(r <- locate_landsat(NULL, s$site, s$base, force = TRUE))
  expect_equal(file.mtime(file.path(s$img, f)), t0)
  expect_equal(r$geo_terrain[match(f, r$file)], c(TRUE, TRUE, FALSE))
})

test_that("double images are downloaded again, results of the old check are replaced", {
  w <- geo_world()
  truth <- geo_view(w, "summer")
  f <- c(double = t1("1993-07-09"), old = t2("1994-07-09"), aside = t2("1995-07-09"), t1 = t1("1996-07-09"))
  two <- (truth + geo_view(w, "summer", dx = 25, dy = 14)) / 2              # two rows averaged, one displaced
  s <- geo_site(w, list(list(file = f[["double"]], season = "summer", nir = two),
                        list(file = f[["old"]], season = "summer", dx = 30, dy = 4),
                        list(file = f[["aside"]], season = "summer", dx = 8, dy = 0),
                        list(file = f[["t1"]], season = "summer", nir = geo_view(w, "summer", ox = 9, oy = -9))))
  s$cases[[1]]$nir <- s$cases[[4]]$nir <- NULL                              # what the archive has
  # as the check up to 0.2.1 left the site: one scene downloaded again at its place, one dropped, and a good
  # Tier 1 scene moved away
  geo_archive(s)(f[["old"]], 30, 4, file.path(s$img, f[["old"]]))
  dir.create(s$aside)
  file.rename(file.path(s$img, f[["aside"]]), file.path(s$aside, f[["aside"]]))
  tf <- file.path(s$img, "lss_final.csv")
  tab <- read.csv(tf)
  tab <- tab[tab$file != f[["aside"]], ]
  tab[, c("geo_status", "geo_z", "geo_support")] <- NA
  tab$geo_dx <- tab$geo_dy <- 0
  i <- match(f[c("old", "t1")], tab$file)
  tab$geo_status[i] <- "relocated"
  tab$geo_dx[i] <- c(30, 9)
  tab$geo_dy[i] <- c(4, -9)
  tab$geo_support[i] <- 2
  write.csv(tab, tf, row.names = FALSE)
  writeLines("file,date,satid,fill_proportion,cloud_proportion,clear_proportion", file.path(s$img, "lss_rejected.csv"))
  writeLines("file,status,quadrants\nx,no match,-", s$log)

  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s, fail = f[["double"]]))
  # called with the scene table, which stands for the whole site: the scene that the old check dropped is not in it
  quiet(r <- locate_landsat(search_image_df(s$site, s$base), s$site, s$base))
  g <- in_files(r, f)
  expect_equal(g$geo_status, c(NA, "relocated", "relocated", "in place"))
  expect_equal(g$geo_dx, c(NA, 30, 8, 0))
  expect_equal(g$geo_dy, c(NA, 4, 0, 0))
  expect_false("geo_support" %in% names(r))
  expect_true(all(r$geo_version == 2))
  expect_equal(read.csv(file.path(s$aside, "scenes.csv"))$geo_reason, "shows the ground twice")
  for (k in c("old", "aside", "t1")) expect_gt(agrees(file.path(s$img, f[[k]]), truth), 0.98)

  # the download of the double image works at the next run
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = geo_archive(s))
  quiet(r <- locate_landsat(NULL, s$site, s$base))
  expect_equal(status(r, f[["double"]]), "in place")
  expect_equal(list.files(s$aside), character(0))
  expect_equal(nrow(read.csv(file.path(s$img, "lss_rejected.csv"))), 0)
  expect_gt(agrees(file.path(s$img, f[["double"]]), truth), 0.98)

  # the rows cannot be laid on each other: still double after the download, so only the first row is taken
  asked <- logical(0)
  local_mocked_bindings(archive_reachable = function() TRUE, fetch_scene = function(file, dx, dy, out, grid, one_row = FALSE) {
    asked <<- c(asked, one_row)
    geo_image(out, if (one_row) truth else two, seed = 9)
    TRUE
  })
  s <- geo_site(w, list(list(file = f[["double"]], season = "summer", nir = two)))
  quiet(r <- locate_landsat(NULL, s$site, s$base))
  expect_equal(asked, c(FALSE, TRUE))
  expect_equal(status(r, f[["double"]]), "in place")
  log <- read.csv(s$log)
  expect_match(log$action[log$file == f[["double"]]], "one row")
})

test_that("nothing is dropped where the check cannot recognise the landscape", {
  # a landscape without a lasting pattern: every scene shows other noise
  w <- geo_world()
  f <- t2("1990-07-12")
  noise <- function(i) 0.2 + 0.03 * smooth_field(w$n, 1, 200 + i)
  oli <- lapply(1:6, function(i) list(file = geo_name("LC08", "T1", sprintf("%d-07-12", 2013 + i)), season = "summer",
                                      nir = noise(i)))
  s <- geo_site(w, c(oli, list(list(file = f, season = "summer", nir = noise(9)))), refs = FALSE)
  expect_message(r <- locate_landsat(NULL, s$site, s$base), "does not recognise the clear Tier 1 scenes")
  expect_equal(status(r, f), "unverified")
  expect_false(dir.exists(s$aside))
})

test_that("the reference is Landsat 8-9 where there is enough of it, the sensors' sample is snow-free", {
  days <- function(y, md) sprintf("%d-%s", y, md)
  f <- c(geo_name("LC08", "T1", days(2013:2024, "07-10")), geo_name("LE07", "T1", days(2000:2024, "07-12")),
         geo_name("LE07", "T1", days(2000:2024, "04-12")), geo_name("LC08", "T1", days(2013:2015, "04-10")),
         geo_name("LT05", "T1", days(1984:1999, "10-12")), geo_name("LC08", "T2", "2020-07-01"))
  oli <- substr(f, 1, 4) == "LC08"; tm <- substr(f, 1, 4) == "LT05"; july <- grepl("_[0-9]{4}07", f)
  info <- geo_scene_info(f, list(lon = 21))
  clear <- rep(c(0.9, 0.5), length.out = length(f))
  ref <- geo_pick_references(info, clear, rep(TRUE, length(f)))
  bin <- function(md) geo_scene_info(geo_name("LC08", "T1", days(2020, md)), list(lon = 21))$bin
  expect_length(ref[[bin("07-10")]], 10)
  expect_true(all(oli[ref[[bin("07-10")]]]))                          # 12 scenes of Landsat 8
  expect_true(any(!oli[ref[[bin("04-12")]]]) && !any(tm[ref[[bin("04-12")]]]))   # 3 only: Landsat 7 as well
  expect_true(all(tm[ref[[bin("10-12")]]]))                           # nothing later than TM
  expect_false(any(grepl("_T2_", f[unlist(ref)])))
  s <- geo_sample(info, clear, rep(TRUE, length(f)), lat = 69, n = 20)
  expect_true(all(july[s]) && !any(tm[s]) && !any(grepl("_T2_", f[s])))
  expect_equal(as.vector(table(info$group[s])[c("OLI", "ETM+", "ETM+ late")]), c(12, 20, 5))
  expect_false(any(geo_sample(info, clear, rep(TRUE, length(f)), lat = -36)))    # July is winter there
  expect_true(any(geo_sample(info, clear, rep(TRUE, length(f)), lat = 3)[!july]))    # the tropics: all year
  expect_false(any(geo_sample(info, clear * 0.1, rep(TRUE, length(f)), lat = 69)))   # overcast scenes show nothing
})

test_that("Tier 1 TM scenes are the reference where later sensors are missing", {
  w <- geo_world()
  g <- c(t1(sprintf("%d-07-12", 1986:1990)), t2("1991-07-12"))
  s <- geo_site(w, c(lapply(g[1:5], function(x) list(file = x, season = "summer")),
                     list(list(file = g[6], season = "summer", dx = 14, dy = 3))), refs = FALSE)
  quiet(r <- locate_landsat(NULL, s$site, s$base, redownload = FALSE))
  expect_equal(status(r, g), c(rep("in place", 5), "relocated"))
  expect_equal(offsets(r, g[6]), c(14, 3))
})

test_that("the check gives the same result with parallel workers", {
  skip_on_cran()
  skip_if(parallelly::availableCores() < 2)
  w <- geo_world()
  f <- t2(c("1990-07-12", "1991-04-20"))
  s <- geo_site(w, list(list(file = f[1], season = "summer", dx = 20, dy = -8),
                        list(file = f[2], season = "winter", snow = TRUE)))
  t <- geo_site(w, s$cases)
  quiet(a <- locate_landsat(NULL, s$site, s$base, redownload = FALSE))
  quiet(b <- locate_landsat(NULL, t$site, t$base, redownload = FALSE, workers = 2))
  expect_equal(as.data.frame(a), as.data.frame(b))
})

test_that("a scene is downloaded at its place, with its WRS rows laid on each other", {
  w <- geo_world()
  n <- w$n
  row <- row(matrix(0, n, n))
  truth <- geo_view(w, "summer")
  d <- tempfile("f"); dir.create(d)
  f <- c(t2("1990-07-12", row = "011"), t1("1990-07-12", row = "012"))
  item <- function(r, tier, platform = "landsat-5", path = "196") {
    list(type = "Feature", id = paste0(platform, r),
         assets = list(red = list(href = "x"), qa_pixel = list(href = "y"), qa_aerosol = list(href = "z")),
         properties = list(platform = platform, `landsat:wrs_path` = path, `landsat:wrs_row` = r,
                           `landsat:collection_category` = tier))
  }
  pass <- function(...) {
    structure(list(type = "FeatureCollection", features = list(...)), class = c("doc_items", "rstac_doc", "list"))
  }
  # the Tier 2 row shows the upper part of the area, 12 columns east and 7 rows north of its place; the
  # Tier 1 row shows the lower part
  rows <- pass(item("011", "T2"), item("012", "T1"), item("012", "T1", "landsat-7"), item("012", "T1", path = "197"))
  asked <- list()
  read_row <- function(ft, area_landsat_dir, aoi, exte, reso, offset = c(0, 0), ...) {
    r <- ft$properties$`landsat:wrs_row`
    asked[[length(asked) + 1]] <<- c(as.numeric(r), offset / reso)
    off <- if (r == "011") c(12, -7) else c(0, 0)
    see <- function(world) {
      v <- w
      v$summer <- world
      geo_view(v, "summer", dx = off[1], dy = off[2], ox = offset[1] / reso, oy = -offset[2] / reso)
    }
    ground <- see(row(w$summer) - w$margin)                                 # which row of the area each pixel shows
    file <- file.path(area_landsat_dir, f[if (r == "011") 1 else 2])
    geo_image(file, see(w$summer), empty = if (r == "011") ground > 90 else ground < 60, seed = 3, noise = 0.001)
    data.frame(file = basename(file), status = "SUCCESS", message = "")
  }
  local_mocked_bindings(stac_search_all = function(...) rows, process_feature = read_row)
  geo_image(file.path(d, "grid.tif"), truth)
  grid <- geo_grid(file.path(d, "grid.tif"))
  out <- file.path(d, "sub", "scene_LT05.tif"); dir.create(dirname(out))
  get <- function(file, ...) {
    asked <<- list()
    out <- file.path(dirname(out), basename(file))
    expect_true(fetch_scene(file, out = out, grid = grid, ...))
    geo_read(out)
  }

  # both rows: Tier 1 first; the other one is read again where its content lies, so that nothing stays empty
  x <- get(f[2], dx = 0, dy = 0)
  expect_equal(asked, list(c(12, 0, 0), c(11, 0, 0), c(11, 12, 7)))
  expect_true(all(x$ok))
  expect_gt(stats::cor(as.vector(x$x), as.vector(truth)), 0.99)
  expect_gt(stats::cor(x$x[row < 60], truth[row < 60]), 0.99)
  # one row only
  x <- get(f[2], dx = 0, dy = 0, one_row = TRUE)
  expect_equal(which(!x$ok), which(row < 60))
  expect_length(asked, 1)
  # a displaced scene of which the area needs one row
  rows <- pass(item("011", "T2"))
  x <- get(f[1], dx = 12, dy = -7)
  expect_equal(asked, list(c(11, 12, 7)))
  expect_equal(which(!x$ok), which(row > 90))
  expect_gt(stats::cor(x$x[x$ok], truth[x$ok]), 0.99)
  # no such pass
  rows <- pass(item("011", "T2", path = "197"))
  expect_error(fetch_scene(f[1], 0, 0, file.path(d, "x.tif"), grid), "not found")
  expect_length(list.files(d, "^fetch"), 0)                                 # no temporary folders left
})
