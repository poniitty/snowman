# How failed downloads are treated: what went wrong, what is tried again, when the run waits, when it stops. No network and no
# real waiting: nap() is replaced and moves a clock.

ok <- function(...) list(state = "ok", what = "the archive sends the file")
busy <- function(...) list(state = "network", what = "the archive answers HTTP 503")
href <- "https://archive/LC08_L2SP_196011_20200101_20200825_02_T1_SR_B4.TIF"

test_that("the messages of GDAL, curl and httr are understood", {
  yes <- c("HTTP error code: 503 - http://h:8123/x.TIF. Retrying again in 1.0 secs" = "HTTP 503",
           "HTTP response code on http://127.0.0.1:8123/blob/x.TIF?st=2020&se=2030: 0" = "no answer",
           "HTTP response code on https://h/landsat-c2/503/LC08_500.TIF?st=1: 403" = "HTTP 403",
           "Error while requesting 'https://h/search'. \nCould not resolve host: h" = "Could not resolve host",
           "HTTP status '429'. Rate limit exceeded" = "HTTP 429",
           "Timeout was reached [h]: Connection timed out after 10001 milliseconds" = "Timeout was reached",
           "Couldn't connect to server [h]: Failed to connect to h port 443 after 0 ms" = "Couldn't connect to server",
           "Server returned nothing (no headers, no data) [h]: Empty reply from server" = "Empty reply from server")
  for (m in names(yes)) { expect_true(says_network(!!m)); expect_equal(network_reason(!!m), yes[[m]]) }
  no <- c("HTTP response code: 404", "HTTP status '400'. Invalid RFC3339 datetime", "[crop] too few values for writing: 3612672 < 4515840",
          "[rast] cannot open this file as a SpatRaster: /vsicurl?pc_url_signing=yes&pc_collection=c&url=https://h:443/503/LC08_500.TIF")
  for (m in no) expect_false(says_network(!!m))
  expect_equal(short_message(no[4]), "[rast] cannot open this file as a SpatRaster: LC08_500.TIF")
})

test_that("a message of GDAL about a lost block is a failure, another warning is not", {
  expect_equal(gdal_try({ warning("something else"); 5 }), 5)
  x <- gdal_try({ warning("GDAL Error 1: x.TIF, band 1: IReadBlock failed at X offset 0, Y offset 0"); 5 })
  expect_true(is_failure(x)); expect_match(x, "IReadBlock")
  x <- gdal_try({ warning("HTTP error code: 503 - h"); stop("cannot open") })
  expect_true(is_failure(x)); expect_match(x, "^cannot open.*503")
})

test_that("files on the disk: a damaged or missing one is given up at once and named", {
  d <- tempfile("f"); dir.create(d)
  r <- terra::rast(nrows = 300, ncols = 300, xmin = 0, xmax = 9000, ymin = 0, ymax = 9000, crs = "EPSG:32634")
  set.seed(1); terra::values(r) <- sample(60000, terra::ncell(r), TRUE)
  f <- file.path(d, sprintf("B%d.TIF", 1:4))
  for (x in f) terra::writeRaster(r, x, datatype = "INT2U", gdal = c("TILED=YES", "BLOCKXSIZE=128", "BLOCKYSIZE=128"))
  b <- readBin(f[2], "raw", file.size(f[2])); half <- file.path(d, "half.TIF"); writeBin(b[seq_len(length(b) %/% 2)], half)
  empty <- file.path(d, "empty.TIF"); file.create(empty); text <- file.path(d, "text.TIF"); writeLines(rep("<html></html>", 20), text)
  expect_equal(archive_answer(f[1])$state, "ok")
  expect_match(archive_answer(file.path(d, "none.TIF"))$what, "missing"); expect_match(archive_answer(empty)$what, "empty")
  expect_match(archive_answer(text)$what, "no TIFF")
  slept <- 0; local_mocked_bindings(nap = function(s) slept <<- slept + s)
  read <- function(address, k) { x <- terra::crop(terra::rast(address), terra::ext(3000, 6000, 0, 3000)); if (!terra::hasValues(x)) stop("nothing"); x }
  x <- read_bands(f, "c", read)
  expect_equal(x$status, "OK"); expect_equal(x$attempts, 1L); expect_length(x$bands, 4)
  expect_equal(terra::values(x$bands[[3]]), terra::values(terra::crop(r, terra::ext(3000, 6000, 0, 3000))), ignore_attr = TRUE)
  for (bad in list(c(half, "damaged on the server"), c(empty, "empty"), c(text, "no TIFF"), c(file.path(d, "none.TIF"), "missing"))) {
    x <- read_bands(c(f[1], bad[1], f[3]), "c", read)
    expect_equal(x$status, "BROKEN"); expect_match(x$message, bad[2])
    expect_match(x$message, paste0("^", sub(".TIF", "", basename(bad[1]))))
  }
  expect_equal(slept, 0)                                               # nothing waits for a damaged file
  x <- read_bands(f, "c", function(address, k) stop("[crop] extents do not overlap"))
  expect_equal(x$status, "NO_OVERLAP"); expect_equal(x$attempts, 1L)
})

test_that("passing faults cost no scene, and only a busy archive costs time", {
  slept <- numeric(0); forgot <- 0L
  local_mocked_bindings(nap = function(s) slept <<- c(slept, s), forget_files = function(urls) forgot <<- forgot + 1L, archive_answer = ok)
  band <- terra::rast(nrows = 2, ncols = 2, vals = 1:4)
  # one failure without a reason: read again at once, the other bands are not
  n <- c(0, 0, 0)
  x <- read_bands(rep(href, 3), "c", function(address, k) { n[k] <<- n[k] + 1; if (k == 2 && n[k] == 1) stop("cannot open"); band })
  expect_equal(x$status, "OK"); expect_equal(x$attempts, 2L); expect_equal(n, c(1, 2, 1)); expect_length(slept, 0); expect_equal(forgot, 1L)
  # GDAL cannot read it at the archive, but the whole file is fine
  local_mocked_bindings(fetch_whole = function(href, file) file.copy(whole, file))
  whole <- tempfile(fileext = ".tif"); terra::writeRaster(band, whole)
  x <- read_bands(rep(href, 2), "c", function(address, k) if (k == 1 && startsWith(address, "/vsicurl")) stop("cannot open") else terra::rast(if (k == 1) address else whole))
  expect_equal(x$status, "OK"); expect_match(x$message, "read from the whole file"); expect_equal(as.vector(terra::values(x$bands[[1]])), 1:4)
  expect_length(slept, 0)
  # the whole file does not come either: the archive has become busy, or the disk is full
  local_mocked_bindings(fetch_whole = function(href, file) list(state = "network", what = "no connection: timed out"))
  x <- read_bands(href, "c", function(address, k) stop("cannot open"))
  expect_equal(x$status, "NETWORK"); expect_match(x$message, "SR_B4: no connection: timed out"); slept <- numeric(0)
  local_mocked_bindings(can_write = function(dir) FALSE)
  x <- read_bands(href, "c", function(address, k) stop("cannot open"))
  expect_equal(x$status, "DISK"); expect_length(slept, 0)
  # busy twice
  answers <- list(busy(), busy(), ok()); local_mocked_bindings(archive_answer = function(...) { a <- answers[[1]]; answers <<- answers[-1]; a })
  i <- 0
  x <- read_bands(href, "c", function(address, k) { i <<- i + 1; if (i <= 2) stop("cannot open"); band })
  expect_equal(x$status, "OK"); expect_length(slept, 2); expect_lt(sum(slept), 20)
  # busy for ever: given up after three times, before the other bands are tried
  local_mocked_bindings(archive_answer = busy); n <- c(0, 0); slept <- numeric(0)
  x <- read_bands(rep(href, 2), "c", function(address, k) { n[k] <<- n[k] + 1; stop("cannot open") })
  expect_equal(x$status, "NETWORK"); expect_match(x$message, "HTTP 503"); expect_equal(n, c(3, 0)); expect_length(slept, 2)
})

# A run of download_rounds() with `n` scenes. outcome(i, turn, clock): the status of scene i at its turn-th attempt; `up`: does the
# archive answer at this time?
play <- function(n, outcome, up = function(clock) TRUE, max_wait = 60, ...) {
  clock <- 0; pauses <- numeric(0); turn <- integer(n); calls <- integer(0)
  local_mocked_bindings(
    nap = function(s) { clock <<- clock + s; pauses <<- c(pauses, s) },
    archive_answer = function(...) if (up(clock)) ok() else busy(), .package = "snowman")
  one <- function(ft) {
    turn[ft$i] <<- turn[ft$i] + 1L; calls <<- c(calls, ft$i); clock <<- clock + 1
    s <- outcome(ft$i, turn[ft$i], clock)
    dplyr::tibble(file = paste0("scene", ft$i), status = s, attempts = 1L, message = if (s == "SUCCESS") "" else paste0("x_SR_B1: reason ", s))
  }
  old <- future::plan(future::sequential); on.exit(future::plan(old), add = TRUE)
  text <- character(0)
  res <- withCallingHandlers(download_rounds(lapply(seq_len(n), function(i) list(i = i)), one, list(), "folder", function(ft) paste0("scene", ft$i),
                                             function(ft) paste0("https://archive/", ft$i), watch = new_watch(60, max_wait), ...),
                             message = function(m) { text <<- c(text, conditionMessage(m)); invokeRestart("muffleMessage") })
  list(res = res, pauses = pauses, turn = turn, calls = calls, text = paste(text, collapse = ""))
}

test_that("damaged files are not tried again and nothing waits for them", {
  x <- play(100, function(i, turn, clock) if (i %in% c(5, 60)) "BROKEN" else if (i == 7) "NO_OVERLAP" else "SUCCESS")
  expect_equal(x$turn, rep(1L, 100)); expect_length(x$pauses, 0)
  expect_equal(x$res$file[x$res$status == "BROKEN"], c("scene5", "scene60")); expect_equal(nrow(x$res), 100)
})

test_that("a few failures are tried again at the end; a scene that keeps failing costs one pause", {
  x <- play(100, function(i, turn, clock) if (i %in% c(5, 60) && turn == 1) "NETWORK" else if (i == 9 && turn < 3) "ERROR" else "SUCCESS")
  expect_true(all(x$res$status == "SUCCESS")); expect_length(x$pauses, 0)      # the archive answers: no waiting
  expect_equal(tail(x$calls, 4), c(5, 9, 60, 9)); expect_equal(x$res$round[c(1, 5, 9)], c(0, 1, 2))
  x <- play(100, function(i, turn, clock) if (i == 5) "NETWORK" else "SUCCESS")
  expect_equal(x$res$status[5], "NETWORK"); expect_equal(x$turn[5], 3L); expect_equal(x$pauses, 60)
})

test_that("an outage stops the run until the archive is back, instead of losing its scenes", {
  up <- function(clock) clock < 20 || clock > 500
  x <- play(100, function(i, turn, clock) if (up(clock)) "SUCCESS" else "NETWORK", up)
  expect_true(all(x$res$status == "SUCCESS"))
  expect_equal(sum(x$turn > 1), 3)                                     # after three failures no other scene is tried
  expect_equal(x$pauses, c(60, 120, 240, 300)); expect_match(x$text, "The archive is busy \\(the archive answers HTTP 503\\): waiting 60 s")
  # it does not come back
  up <- function(clock) clock < 20
  x <- play(100, function(i, turn, clock) if (up(clock)) "SUCCESS" else "NETWORK", up, max_wait = 10)
  expect_equal(sum(x$pauses), 600); expect_match(x$text, "did not come back in 10 min")
  expect_equal(sum(x$res$status == "SUCCESS"), 19); expect_equal(sum(x$turn == 0), 78)
  expect_equal(unique(x$res$message[x$turn == 0]), "not tried: the archive was busy or out of reach"); expect_equal(x$res$file, paste0("scene", 1:100))
})

test_that("while many scenes are missing and every round brings some, there are more rounds", {
  set.seed(2); need <- sample(1:7, 60, TRUE)
  x <- play(60, function(i, turn, clock) if (turn >= need[i]) "SUCCESS" else "NETWORK", max_wait = 600)
  expect_lte(sum(x$res$status != "SUCCESS"), 5); expect_gt(max(x$res$round), 2)
  x <- play(60, function(i, turn, clock) if (i > 40) "ERROR" else "SUCCESS")
  expect_equal(max(x$turn), 3L)                                        # no progress: the normal number of rounds
  expect_length(x$pauses, 0)
})

test_that("the run stops when nothing can be written or nothing works", {
  expect_error(play(50, function(i, turn, clock) if (i < 9) "SUCCESS" else "DISK"), "cannot be written to folder: the disk is full, the quota")
  expect_error(play(50, function(i, turn, clock) "ERROR"), "None of the first 1[67] scenes could be downloaded.*reason ERROR")
  x <- play(12, function(i, turn, clock) "BROKEN")                     # the last few missing scenes of a site: no reason to stop
  expect_equal(x$res$status, rep("BROKEN", 12))
  x <- play(50, function(i, turn, clock) "BROKEN", max_failed = 1)     # wanted so
  expect_equal(x$res$status, rep("BROKEN", 50)); expect_length(x$pauses, 0)
})

test_that("the geolocation step goes on when displaced scenes have no data at their place", {
  local_mocked_bindings(fetch_scene = function(file, ...) if (file == "scene20") TRUE else stop_download("BROKEN", "no data in the area"),
                        archive_answer = ok)
  x <- fetch_scenes(paste0("scene", 1:20), rep(500, 20), rep(0, 20), file.path(tempdir(), paste0("scene", 1:20)), grid = NULL)
  expect_true(x[[20]]); expect_equal(unique(unlist(x[1:19])), "no data in the area"); expect_false(attr(x, "no_archive"))
})

test_that("a scene whose function fails with an error counts as failed", {
  x <- play(5, function(i, turn, clock) if (i == 2) stop("unexpected\nsecond line") else "SUCCESS")
  expect_equal(x$res$status, c("SUCCESS", "ERROR", rep("SUCCESS", 3))); expect_equal(x$res$message[2], "unexpected"); expect_equal(x$turn[2], 3L)
})

test_that("many missing scenes stop the function, a few do not", {
  log <- function(broken = 0, network = 0, fine = 100) dplyr::tibble(
    file = "f", status = rep(c("SUCCESS", "BROKEN", "NETWORK"), c(fine, broken, network)), message = rep(c("", "a_SR_B1: missing", "a_SR_B1: HTTP 503"), c(fine, broken, network)))
  expect_silent(stop_if_many_failed(NULL, 0, 0.05, "d"))
  expect_silent(stop_if_many_failed(log(5), 0, 0.05, "d"))
  expect_error(stop_if_many_failed(log(6), 0, 0.05, "d"), "6 of 106 scenes \\(6 %\\).*6 missing or damaged on the server\\. All other scenes are kept")
  expect_silent(stop_if_many_failed(log(6), 900, 0.05, "d"))           # of all scenes of the site
  expect_silent(stop_if_many_failed(log(6), 0, 1, "d"))
  expect_silent(stop_if_many_failed(log(3, 0, 0), 0, 0.05, "d"))
  expect_error(stop_if_many_failed(log(2, 30), 0, 0.05, "d"), "30 not reached.*last message: HTTP 503.*2 missing.*Call the function again.*later if the archive is busy")
  expect_message(report_downloads(log(2, 1), 7, "d"), "7 known from earlier runs, 100 downloaded, 2 missing or damaged on the server, 1 not reached")
  expect_no_warning(suppressMessages(report_downloads(log(2, 1), 7, "d")))
})

test_that("a search is repeated while the catalogue is busy, and stops when it is refused", {
  slept <- numeric(0); local_mocked_bindings(nap = function(s) slept <<- c(slept, s), archive_answer = ok); i <- 0
  quiet <- function(x) suppressMessages(x)
  expect_equal(quiet(stac_with_retry(function() { i <<- i + 1; if (i < 4) stop("HTTP status '503'. busy"); "found" })), "found")
  expect_equal(slept, c(10, 20, 40))
  slept <- numeric(0)
  expect_error(quiet(stac_with_retry(function() stop("HTTP status '400'. Invalid datetime"), label = "The search")), "The search was refused: HTTP status '400'")
  expect_length(slept, 0)
  # the catalogue answers, but the request fails for a reason of its own
  expect_error(quiet(stac_with_retry(function() stop("an error in R"), label = "The search")), "failed five times, although the catalogue answers: an error in R")
  expect_equal(sum(slept), 150)
  # no connection: the archive says why
  local_mocked_bindings(archive_answer = function(...) list(state = "network", what = "no connection: Could not resolve host"))
  said <- character(0)
  e <- withCallingHandlers(tryCatch(stac_with_retry(function() stop("Could not determine STAC version in URL ''"), new_watch(max_wait = 2), "The search"), error = function(e) e),
                           message = function(m) { said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_match(said[1], "The search failed (Could not resolve host): waiting 10 s", fixed = TRUE)
  expect_s3_class(e, "snowman_download"); expect_equal(e$status, "NETWORK"); expect_match(conditionMessage(e), "also after waiting 2 min: Could not resolve host")
})

test_that("map tiles are complete, or the step stops and names the tile", {
  slept <- 0; local_mocked_bindings(nap = function(s) slept <<- slept + s, forget_files = function(urls) NULL, archive_answer = ok)
  tiles <- c("https://a/t1.tif", "https://a/t2.tif"); i <- 0
  run <- function(urls) { i <<- i + 1; if (i == 1) stop("cannot open t2.tif"); length(urls) }
  expect_equal(read_tiles(tiles, "c", run, "The map"), 2); expect_equal(slept, 0)
  i <- 0; expect_error(read_tiles(tiles, "c", function(urls) { i <<- i + 1; stop("cannot open") }, "The map"), "The map could not be read: cannot open"); expect_equal(i, 3)
  local_mocked_bindings(archive_answer = function(href) if (grepl("t2", href)) list(state = "broken", what = "missing on the server (HTTP 404)") else ok())
  expect_error(read_tiles(tiles, "c", function(urls) stop("cannot open"), "The map"), "t2.tif is missing on the server")
  f <- tempfile(fileext = ".vrt"); writeLines("<SourceFilename>/vsicurl?x&url=https://a/t1.tif</SourceFilename>", f)
  expect_error(check_vrt(f, tiles), "cannot open t2.tif"); expect_true(check_vrt(f, tiles[1]))
})

test_that("scenes of the log are not downloaded again as long as the site has their pass", {
  d <- tempfile("img"); dir.create(d); f <- function(row, day) paste0("LC08_L2SP_1960", row, "_", day, "_20220506_02_T1_101010GMT.tif")
  write.csv(data.frame(time = "t", file = c(f(11, "20200101"), f(12, "20200101"), f(11, "20200117"), f(12, "20200202"), f(11, "20200218"), f(11, "20200218")),
                       status = c("SUCCESS", "NOT_NEEDED", "SUCCESS", "NO_OVERLAP", "SUCCESS", "BROKEN"), attempts = 1, round = 0, message = ""),
            file.path(d, "download_log.csv"), row.names = FALSE)
  # the pass of 17 January has no image any more; that of 18 February failed at its last attempt
  expect_equal(done_landsat_scenes(d, c("LC08_196_20200101", "LC08_196_20200218")), c("LC08_196011_20200101", "LC08_196012_20200101", "LC08_196012_20200202"))
  expect_equal(done_landsat_scenes(tempfile(), "x"), character(0))
  expect_true(can_write(d)); expect_false(can_write(file.path(d, "no", "folder")))
})

test_that("downloads use separate processes, also where the user's plan forks", {
  skip_on_cran(); skip_if(!parallelly::supportsMulticore())
  old <- future::plan(future::multicore, workers = 2); on.exit(future::plan(old), add = TRUE)
  suppressMessages(back <- set_download_workers(2))
  expect_s3_class(future::plan(), "multisession"); expect_s3_class(back, "multicore")
  future::plan(future::multisession, workers = 2)
  expect_message(expect_null(set_download_workers(4)), "Reusing existing parallel plan with 2")
  # the same for the other steps: forked workers wait for ever for the threads of LightGBM once the main process has used it
  future::plan(future::multicore, workers = 2)
  back <- use_workers(2)
  expect_s3_class(future::plan(), "multisession")
  back(); expect_s3_class(future::plan(), "multicore")
  future::plan(future::sequential)
})

test_that("there can be many more download workers than cores", {
  skip_on_cran()
  opt <- options(mc.cores = 1); old <- future::plan(future::sequential); on.exit({ future::plan(old); options(opt) }, add = TRUE)
  expect_message(set_download_workers(4), "Downloads with 4 parallel R processes")
  expect_equal(future::nbrOfWorkers(), 4, ignore_attr = TRUE)
  future::plan(future::sequential)
})

test_that("Sentinel-2 entries of both forms of the catalogue are read alike", {
  new <- list(id = "S2A_MSIL2A_20261230T110351_R094_T32VMN_20261230T153444",
              properties = list(platform = "sentinel-2a", datetime = "2026-12-30T11:03:51.024000Z", created = "2026-12-31T19:53:46.085511Z",
                                `grid:code` = "MGRS-32VMN", `proj:code` = "EPSG:32632"))
  old <- list(id = "S2A_MSIL2A_20261127T105321_R051_T32VMN_20261127T152002",
              properties = list(platform = "Sentinel-2A", datetime = "2026-11-27T10:53:21.024000Z", `s2:mgrs_tile` = "32VMN", `proj:epsg` = 32632L,
                                `s2:generation_time` = "2026-11-27T15:20:02.000000Z"))
  x <- s2_catalogue_entry(new)
  expect_equal(x$properties$platform, "Sentinel-2A"); expect_equal(x$properties$`s2:mgrs_tile`, "32VMN"); expect_equal(x$properties$`proj:epsg`, 32632L)
  expect_equal(s2_item_file(x), "S2A_MSIL2A_T32VMN_20261230_20261231_110351GMT.tif")
  expect_equal(s2_short(x$properties$platform), "S2A")
  expect_identical(s2_catalogue_entry(old), old)
  # without grid:code the tile is in the name of the image
  new$properties$`grid:code` <- NULL
  expect_equal(s2_catalogue_entry(new)$properties$`s2:mgrs_tile`, "32VMN")
})
