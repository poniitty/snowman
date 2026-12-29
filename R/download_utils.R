# ==========================================================================
# Internal helpers shared by extract_landsat() and extract_sentinel2(): bookkeeping of known scenes, the downloads
# with their retries, the download log, the elevation model and the clear-sky check. How the archive is asked and
# waited for is in archive.R.
#
# Scenes are identified by a "scene group": satellite + orbit unit (Landsat WRS
# path / Sentinel-2 MGRS tile) + acquisition date. Same-date images of one group
# are mosaicked into one file, so a group corresponds to one output image.
# ==========================================================================

# Internal: areas (m2) of geometries in degrees, measured in the projected CRS `crs` (the site's UTM zone).
# sf::st_area() measures degrees with the package lwgeom while s2 is switched off, as it is where the footprints
# are cut, and stops where lwgeom is not installed.
area_m2 <- function(x, crs) as.numeric(sf::st_area(sf::st_transform(sf::st_geometry(x), crs)))

# Internal: sensor of image files from their names ("landsat", "sentinel2" or NA)
image_sensor <- function(files) {
  b <- basename(files)
  ifelse(grepl("^S2[A-D]_MSIL2A_", b), "sentinel2",
         ifelse(grepl("^L[CETOM]0[1-9]_", b), "landsat", NA_character_))
}

# Internal: Landsat and Sentinel-2 data of a site must be in separate base directories: they use the
# same folders and file names (predictors/COPDEM.tif, ESALC.tif, medianindices.tif, ...) on different
# grids, so one would overwrite or be mixed with the other. Stops if the site folder holds images or
# classifications of the other sensor.
check_single_sensor <- function(site_dir, sensor) {
  f <- c(list.files(file.path(site_dir, "imagery"), pattern = "GMT.tif$"),
         list.files(file.path(site_dir, "classifications"), pattern = "GMT.tif$"))
  other <- setdiff(unique(stats::na.omit(image_sensor(f))), sensor)
  if (length(other)) {
    lab <- c(landsat = "Landsat", sentinel2 = "Sentinel-2")
    stop(site_dir, " already holds ", lab[other], " data. Landsat and Sentinel-2 must be kept in separate ",
         "base directories (they use the same predictor and table file names on different grids): give ",
         "the ", lab[sensor], " functions another base directory.", call. = FALSE)
  }
  invisible(TRUE)
}

# Internal: scene group keys from output file names
# (<sat>_<x>_<path/row or tile>_<date>_...): satellite, first three characters of
# field 3 for Landsat (WRS path) or the whole field for Sentinel-2 (tile), date.
group_from_file <- function(files, sensor = c("landsat", "sentinel2")) {
  sensor <- match.arg(sensor)
  if (!length(files)) return(character(0))
  p <- strsplit(basename(files), "_")
  vapply(p, function(z) {
    if (length(z) < 4) return(NA_character_)
    if (sensor == "landsat") return(paste(z[1], substr(z[3], 1, 3), z[4], sep = "_"))
    # Sentinel-2: <sat>_<tile>_<date>_<time> (one satellite can pass twice a day at high latitudes)
    paste(z[1], z[3], z[4], if (length(z) >= 6) sub("GMT.tif$", "", z[6]) else "", sep = "_")
  }, character(1))
}

# Internal: scene groups that need no download: images on disk, scenes already in
# the final scene table (their images may have been deleted after
# classification), and scenes rejected earlier as too cloudy. Failed downloads
# are not in any of these, so they are attempted again on the next run.
known_groups <- function(image_dir, final_csv, rejected_csv, sensor) {
  f <- list.files(image_dir, pattern = "GMT.tif$")
  for (csv in c(final_csv, rejected_csv)) {
    p <- file.path(image_dir, csv)
    if (file.exists(p)) f <- c(f, readr::read_csv(p, show_col_types = FALSE, col_types = readr::cols(.default = "c"))$file)
  }
  unique(stats::na.omit(group_from_file(f, sensor)))
}

# Internal: downloads the scenes `features` in parallel. FUN(feature, ...) returns a one-row tibble (file, status, attempts,
# message); its status decides what happens next:
#   SUCCESS, EXISTS, NO_OVERLAP   done
#   BROKEN    missing or damaged on the server: not tried again in this run, and nothing waits for it
#   NETWORK   the archive was busy or out of reach: tried again in a further round
#   ERROR     another reason, also a worker that died: tried again in a further round
#   DISK      images cannot be written here: the run stops
# A few failures are normal and hold up nothing: the scenes are tried again at the end. When half of the last scenes
# failed because of the archive, the whole run waits until it answers again (wait_for_archive()), instead of letting
# every scene fail; if it happens again at once, the run goes on with half as many workers. There are `retry_rounds`
# further rounds, and up to 10 as long as many scenes are missing and every round brings some of them. When the time that
# `watch` allows for waiting is used up, the run ends; the scenes that were not tried get the status NETWORK.
# file_fun, href_fun: feature -> name of its image, address of one of its files. n_known: scenes that the site has already, and
# max_failed: share of all its scenes, for what counts as many. When none of the first 16 scenes comes although the archive
# answers, the run stops, because the cause is then a common one; with max_failed = 1 it goes on.
download_rounds <- function(features, FUN, fun_args, image_dir, file_fun, href_fun, retry_rounds = 2, watch = new_watch(),
                            n_known = 0, max_failed = 0.05) {
  n <- length(features)
  row <- function(i, status, attempts, message) {
    dplyr::tibble(file = tryCatch(as.character(file_fun(features[[i]])), error = function(e) NA_character_),
                  status = status, attempts = as.integer(attempts), message = substr(message, 1, 500))
  }
  if (!n) return(dplyr::tibble(file = character(0), status = character(0), attempts = integer(0), message = character(0),
                               round = integer(0)))
  res <- vector("list", n); status <- rep(NA_character_, n)
  good <- c("SUCCESS", "EXISTS", "NO_OVERLAP")
  recent <- character(0)                     # how the scenes since the last pause ended, in their order
  busy <- 0L                                 # pauses in a row for an archive that answers, but not to all workers
  witness <- NULL                            # a file that came: if it does not come now, the archive is the problem
  round <- 0L; todo <- seq_len(n); t0 <- Sys.time(); t_msg <- t0; done_n <- 0L; waited0 <- watch$waited

  launch <- function(i) {
    future::future(do.call(FUN, c(list(ft), fun_args)), globals = list(FUN = FUN, ft = features[[i]], fun_args = fun_args),
                   packages = c("snowman", "terra", "sf"), seed = TRUE)
  }
  done <- function(i, v) {
    if (inherits(v, "error")) {
      why <- strsplit(conditionMessage(v), "\n")[[1]][1]
      if (inherits(v, "FutureError")) message("  a parallel worker stopped (", substr(why, 1, 200), "); its scene is tried again later")
      v <- row(i, "ERROR", 1L, if (inherits(v, "FutureError")) paste("worker stopped:", why) else why)
    }
    v$round <- round
    res[[i]] <<- v; status[i] <<- v$status; recent <<- c(recent, v$status); done_n <<- done_n + 1L
    if (v$status == "SUCCESS") {
      witness <<- tryCatch(href_fun(features[[i]]), error = function(e) witness)
      if (length(recent) >= 4 * future::nbrOfWorkers() && !any(utils::tail(recent, 4 * future::nbrOfWorkers()) == "NETWORK")) {
        calm_down(watch); busy <<- 0L
      }
    }
    now <- Sys.time()
    if (as.numeric(difftime(now, t_msg, units = "secs")) >= 60) {
      t_msg <<- now; el <- as.numeric(difftime(now, t0, units = "mins")) - (watch$waited - waited0) / 60
      message(sprintf("  %d of %d scene(s) done (%d ok), %.1f min, about %.0f min left", done_n, length(todo),
                      sum(status[todo] %in% good), as.numeric(difftime(now, t0, units = "mins")), el / done_n * (length(todo) - done_n)))
    }
  }
  many_fail <- function() {
    x <- utils::tail(recent, max(4L, 2L * future::nbrOfWorkers())) == "NETWORK"
    sum(x) >= 3 && mean(x) >= 0.5
  }
  nothing_works <- function() max_failed < 1 && round == 0L && length(recent) >= 16 && all(status[!is.na(status)] %in% c("ERROR", "BROKEN"))
  hold <- function() any(recent == "DISK") || many_fail() || nothing_works()
  resume <- function() {
    if (any(status %in% "DISK"))
      stop("Images cannot be written to ", image_dir, ": the disk is full, the quota is used up or the folder is write-protected. ",
           "The images downloaded until now are kept: when there is space again, the same call goes on from them.", call. = FALSE)
    if (nothing_works()) {
      m <- vapply(res[!is.na(status)], function(r) sub("^[^:]*_(SR|ST|QA|B[0-9])[^:]*: ", "", r$message), "")
      stop("None of the first ", length(m), " scenes could be downloaded, although the archive answers, so the others are not tried. The ",
           "most common reason: ", names(sort(table(m), decreasing = TRUE))[1], call. = FALSE)
    }
    ask <- if (is.null(witness)) tryCatch(href_fun(features[[which(status == "NETWORK")[1]]]), error = function(e) stac_url()) else witness
    answers <- archive_answer(ask)$state != "network"
    if (!wait_for_archive(watch, ask, busy = answers)) return(FALSE)
    busy <<- if (answers) busy + 1L else 0L
    k <- future::nbrOfWorkers()
    if (busy >= 2L && k > 1L) {
      message("  going on with ", k %/% 2L, " instead of ", k, " workers")
      restart_workers(k %/% 2L); busy <<- 0L
    }
    recent <<- character(0)
    TRUE
  }

  repeat {
    rest <- run_pool(todo, launch, done, hold, resume)
    for (i in rest) { res[[i]] <- row(i, "NETWORK", 0L, "not tried: the archive was busy or out of reach"); res[[i]]$round <- round; status[i] <- "NETWORK" }
    again <- which(status %in% c("NETWORK", "ERROR"))
    if (round > 0L) message("  ", length(todo) - length(again), " of ", length(todo), " came this time")
    if (length(rest)) { message("  The archive did not come back in ", in_words(watch$waited), " of waiting: the downloads end here"); break }
    if (!length(again)) break
    many <- length(again) > max(5, max_failed * (n_known + n))
    if (round >= retry_rounds && !(many && length(again) < length(todo) && round < 10L)) break
    round <- round + 1L
    # Time has passed for the scenes that failed early, so the first new attempt follows at once if the archive answers
    if (any(status[again] == "NETWORK")) {
      ask <- if (is.null(witness)) href_fun(features[[again[status[again] == "NETWORK"][1]]]) else witness
      if (!wait_for_archive(watch, ask, busy = round > 1L)) break
    }
    message(length(again), " scene(s) are tried again")
    todo <- again; recent <- character(0); done_n <- 0L; t0 <- Sys.time(); waited0 <- watch$waited
  }
  dplyr::bind_rows(res)
}

# Internal: append the outcome of this run's downloads to <image_dir>/download_log.csv
write_download_log <- function(res, image_dir) {
  if (is.null(res) || !nrow(res)) return(invisible(NULL))
  res$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  f <- file.path(image_dir, "download_log.csv")
  readr::write_csv(res[, c("time", "file", "status", "attempts", "round", "message")], f, append = file.exists(f))
  invisible(NULL)
}

# Internal: log rows of scenes that were not tried, because the archive did not come back during the clear-sky check
not_tried <- function(features, file_fun, watch) {
  message("The archive did not come back in ", in_words(watch$waited), " of waiting: ", length(features), " scene(s) are not tried in this run")
  dplyr::tibble(file = vapply(features, file_fun, ""), status = "NETWORK", attempts = 0L,
                message = "not tried: the archive was busy or out of reach", round = 0L)
}

# Internal: the statuses of scenes that are missing although they were asked for
failed_status <- c("BROKEN", "NETWORK", "ERROR")

# Internal: summary message after the downloads. A few scenes that did not come are normal, so no warning.
report_downloads <- function(res, n_known, image_dir) {
  n <- function(s) sum(res$status %in% s)
  bad <- c("missing or damaged on the server" = n("BROKEN"), "not reached (busy archive or no connection)" = n("NETWORK"),
           "failed for another reason" = n("ERROR"))
  bad <- bad[bad > 0]
  message("Scenes: ", n_known, " known from earlier runs, ", n(c("SUCCESS", "EXISTS")), " downloaded",
          if (length(bad)) paste0(", ", paste(bad, names(bad), collapse = ", "), " (see ", file.path(image_dir, "download_log.csv"),
                                  "; tried again at the next run)"))
  invisible(NULL)
}

# Internal: stops when so many scenes did not come that the site should not be used as it is: more than `max_failed` (a share) of
# all its scenes, and more than 5. Called after the scene table has been written, so that the next call goes on from there.
stop_if_many_failed <- function(res, n_known, max_failed, image_dir) {
  if (is.null(res)) return(invisible(NULL))
  lost <- res[res$status %in% failed_status, ]; total <- n_known + sum(res$status != "NO_OVERLAP")
  if (nrow(lost) <= max(5, max_failed * total)) return(invisible(NULL))
  what <- c(NETWORK = "not reached, because the archive was busy or there was no connection", BROKEN = "missing or damaged on the server",
            ERROR = "failed for another reason")
  parts <- vapply(intersect(names(what), lost$status), function(k) {
    m <- lost$message[lost$status == k & !grepl("^not tried", lost$message)]
    paste0(sum(lost$status == k), " ", what[[k]],
           if (k != "BROKEN" && length(m)) paste0(" (last message: ", short_message(sub("^[^ ]*_[^ ]*: ", "", m[length(m)]), 160), ")"))
  }, "")
  stop(nrow(lost), " of ", total, " scenes (", round(100 * nrow(lost) / total), " %) could not be downloaded: ", paste(parts, collapse = "; "),
       ". All other scenes are kept and are in the scene table. ",
       if (any(lost$status != "BROKEN")) paste0("Call the function again to go on with the missing ones", if (any(lost$status == "NETWORK"))
         ", later if the archive is busy", ". "), "With max_failed = 1 it goes on without them. Every message: ",
       file.path(image_dir, "download_log.csv"), call. = FALSE)
}

# Internal: catalogue cloud filter at the level of acquisitions. An acquisition (one satellite pass:
# the S2 tiles or Landsat WRS rows of one overpass) is kept with ALL its tiles when at least one of
# its tiles has catalogue cloud cover below `minclouds` (or none recorded). Filtering tile by tile
# kept only the clear tile of an acquisition straddling two tiles, and the image then covered only
# part of the AOI. The cloudiness of the AOI itself is checked after the download (clear proportion
# of the mosaic). features: STAC items; acq_key: function(item) -> key. Returns a logical per item.
cloud_pass_acq <- function(features, acq_key, minclouds) {
  if (!length(features)) return(logical(0))
  cc <- vapply(features, function(x) {
    v <- x$properties$`eo:cloud_cover`
    if (is.null(v) || !length(v)) NA_real_ else suppressWarnings(as.numeric(v[[1]]))
  }, numeric(1))
  acq <- vapply(features, acq_key, character(1))
  pass <- is.na(cc) | cc < minclouds
  acq %in% acq[pass]
}

# Internal: acquisitions that need no further tiles. Every acquisition with a known image is closed
# (complete images, images deleted after classification, images rejected as cloudy), except those
# whose only known images are still on disk and leave part of the AOI empty (fill proportion >=
# fill_tol): their missing tiles are searched again, downloaded and mosaicked with them. Tiles that
# were rejected because they do not reach the AOI (empty, no cloud value) do not close an
# acquisition; they stay excluded tile by tile.
# acq_of: function(files) -> acquisition keys in the form the STAC search builds from the items.
# coverages: function(files) -> fill proportions, for images that are not in the scene table yet (of a run that ended early)
closed_acquisitions <- function(image_dir, final_csv, rejected_csv, acq_of, fill_tol = 0.005, coverages = NULL) {
  rd <- function(f) {
    p <- file.path(image_dir, f)
    if (file.exists(p)) readr::read_csv(p, show_col_types = FALSE, col_types = readr::cols(.default = "c")) else NULL
  }
  on_disk <- list.files(image_dir, pattern = "GMT.tif$")
  fin <- rd(final_csv)
  rej <- dplyr::bind_rows(lapply(rejected_csv, rd))
  if (!is.null(rej) && nrow(rej) && all(c("fill_proportion", "cloud_proportion") %in% names(rej))) {
    tile_only <- is.na(rej$cloud_proportion) & suppressWarnings(as.numeric(rej$fill_proportion)) >= 0.99
    rej <- rej[!tile_only %in% TRUE, ]
  }
  rejected <- if ("file" %in% names(rej)) rej$file else character(0)
  files <- unique(c(on_disk, fin$file, rejected))
  if (!length(files)) return(character(0))
  fill <- if (!is.null(fin) && "fill_proportion" %in% names(fin)) {
    suppressWarnings(as.numeric(fin$fill_proportion))[match(files, fin$file)]
  } else rep(NA_real_, length(files))
  fresh <- which(files %in% on_disk & !files %in% c(fin$file, rejected))
  if (length(fresh) && !is.null(coverages)) fill[fresh] <- coverages(files[fresh])
  open <- files %in% on_disk & !files %in% rejected & !is.na(fill) & fill >= fill_tol
  # images that locate_landsat() moved or corrected: new rows at the nominal place must not be joined with them
  if (!is.null(fin) && "geo_status" %in% names(fin)) {
    num <- function(v) { x <- if (v %in% names(fin)) suppressWarnings(as.numeric(fin[[v]])) else 0; ifelse(is.na(x), 0, x) }
    moved <- fin$geo_status %in% "relocated" | num("geo_dx") != 0 | num("geo_dy") != 0 |
      (if ("geo_terrain" %in% names(fin)) as.character(fin$geo_terrain) %in% "TRUE" else FALSE)
    open <- open & !files %in% fin$file[moved]
  }
  a <- acq_of(files)
  unique(stats::na.omit(a[!open]))
}

# Internal: share of the area without data in image files, read in parallel on the workers of the current plan (NA: cannot be read)
fill_of_images <- function(files, image_dir, coverages) {
  message("Reading ", length(files), " image(s) of a run that ended before its scene table was written")
  x <- dplyr::bind_rows(future.apply::future_lapply(files, coverages, image_dir = image_dir, future.seed = TRUE,
                                                    future.packages = c("terra", "dplyr"), future.scheduling = 5))
  x$fill_proportion[match(files, x$file)]
}

# Internal: catalogue data (text columns, as in lss.csv) of the items whose image is among `files`; `item`: their number
item_meta <- function(features, file_fun, files) {
  f <- vapply(features, file_fun, "")
  i <- which(f %in% files & !duplicated(f))
  text <- function(nm) vapply(features[i], function(x) { v <- x$properties[[nm]]; if (is.null(v) || !length(v)) NA_character_ else as.character(v[[1]]) }, "")
  dplyr::tibble(id = as.character(i), file = f[i], DATE_ACQUIRED = substr(text("datetime"), 1, 10), CLOUD_COVER = text("eo:cloud_cover"),
                SUN_ELEVATION = text("view:sun_elevation"), item = i)
}

# Internal: fills empty cells of the columns `cols` of a scene table (text columns, or NULL) from `meta`, by file name
fill_from_meta <- function(tbl, meta, cols) {
  if (is.null(tbl) || is.null(meta) || !nrow(tbl) || !nrow(meta)) return(tbl)
  k <- match(tbl$file, meta$file)
  for (v in intersect(cols, intersect(names(tbl), names(meta)))) {
    i <- which(is.na(tbl[[v]]) & !is.na(meta[[v]][k]))
    if (length(i)) tbl[[v]][i] <- as.character(meta[[v]][k[i]])
  }
  tbl
}

# Internal: images of earlier runs that are mosaicked again with new tiles of the same acquisition.
# Their old classifications are deleted, so that classify_*() classifies the completed image.
drop_stale_classifications <- function(image_dir, files) {
  if (!length(files)) return(invisible(NULL))
  cdir <- file.path(dirname(image_dir), "classifications")
  unlink(file.path(cdir, files))
  invisible(NULL)
}

# ==========================================================================
# Digital elevation model
#
# The DEM is the Copernicus GLO-30 DEM ("cop-dem-glo-30" on the Planetary Computer), written as
# predictors/COPDEM.tif. Earlier versions used the ALOS World 3D DSM (ALOSDEM.tif); sites processed
# with them keep working: dem_path() takes COPDEM.tif when it exists and ALOSDEM.tif otherwise.
# ==========================================================================

# Internal: path of the site's DEM in `predictor_dir` (suffix "30": the 30 m DEM of the Sentinel-2
# predictors): COPDEM<suffix>.tif, or ALOSDEM<suffix>.tif of earlier versions
dem_path <- function(predictor_dir, suffix = "") {
  for (nm in c("COPDEM", "ALOSDEM")) {
    f <- file.path(predictor_dir, paste0(nm, suffix, ".tif"))
    if (file.exists(f)) return(f)
  }
  stop("No DEM (COPDEM", suffix, ".tif or ALOSDEM", suffix, ".tif) in ", predictor_dir,
       ": run the predictor step first", call. = FALSE)
}

# Internal: 30 m DEM for the extent `te` (xmin, ymin, xmax, ymax) in `crs_wkt`. The tiles are combined
# into one virtual mosaic and warped in one step (no seams along tile borders); small voids are filled
# from their neighbours, values below 0 m (sea) and remaining voids become 0. Returns an in-memory
# SpatRaster named "elevation". `collection` "cop-dem-glo-30" (default) or "alos-dem".
download_dem30 <- function(te, crs_wkt, tmp_dir, collection = "cop-dem-glo-30") {
  pattern <- if (collection == "alos-dem") "_DSM.tif" else "DEM.tif"
  nodata <- if (collection == "alos-dem") "-9999" else "-32767"
  box <- sf::st_as_sfc(sf::st_bbox(c(xmin = te[[1]], ymin = te[[2]], xmax = te[[3]], ymax = te[[4]]),
                                   crs = sf::st_crs(crs_wkt)))
  bb <- as.numeric(sf::st_bbox(sf::st_transform(box, 4326)))
  it_obj <- stac_with_retry(function() {
    rstac::stac(stac_url()) %>% rstac::stac_search(collections = collection, bbox = bb, limit = 1000) %>% rstac::get_request()
  }, label = paste("The search in the catalogue", collection))
  hrefs <- unique(unlist(lapply(it_obj$features, function(ft) { u <- sort(rstac::assets_url(ft)); u[endsWith(u, pattern)] })))
  if (length(hrefs) == 0) stop("No ", collection, " tiles found for the area")
  vrt_file <- tempfile("dem_", tmp_dir, ".vrt"); dem_file <- tempfile("dem_", tmp_dir, ".tif")
  on.exit(unlink(c(vrt_file, dem_file)), add = TRUE)
  # All tiles of the catalogue must be there: one that cannot be read would look like the sea (which has no tiles)
  read_tiles(hrefs, collection, function(urls) {
    # "-resolution highest": tiles north of 50 N (Copernicus) / 60 N (ALOS) have coarser longitude spacing
    sf::gdal_utils("buildvrt", source = urls, destination = vrt_file, quiet = TRUE,
                   options = c("-resolution", "highest", "-srcnodata", nodata, "-vrtnodata", nodata))
    check_vrt(vrt_file, urls)
    sf::gdal_utils("warp", source = vrt_file, destination = dem_file, quiet = TRUE,
                   options = c("-t_srs", crs_wkt, "-te", as.character(te), "-tr", c(30, 30),
                               "-r", "bilinear", "-dstnodata", "-9999", "-overwrite"))
    TRUE
  }, "The elevation model")
  dem <- terra::rast(dem_file) * 1      # into memory, so the temporary files can be deleted
  dem[dem < -500] <- NA
  for (i in 1:20) {
    if (!any(is.na(terra::values(dem, mat = FALSE)))) break
    dem <- terra::focal(dem, 3, "mean", na.policy = "only", na.rm = TRUE)
  }
  dem[dem < 0] <- 0
  dem[is.na(dem)] <- 0
  names(dem) <- "elevation"
  dem
}

# ==========================================================================
# Clear-sky screening of acquisitions over the AOI from their QA band only
#
# Before any full download, the QA band of every tile (Landsat WRS row, Sentinel-2 MGRS tile) of an
# acquisition is read for the AOI alone (a few hundred kB instead of all bands). From it:
#  * the tiles needed to cover the AOI: added largest valid coverage first, each kept when it adds
#    at least 0.1 % of the AOI with data (the data decide, not the catalogue footprints);
#  * the clear proportion of the AOI in the mosaic of these tiles (pixels with data that are not
#    cloud), the same measure as the check after the download.
# Acquisitions with less than `min_clear` clear are not downloaded at all. This replaces the
# catalogue's cloud cover of whole scenes, which says little about a small AOI: scenes mostly
# cloudy elsewhere can be clear over the AOI, and the other way round.
# ==========================================================================

# Classes of QA values: 0 = no data, 1 = cloud, 2 = clear (land, water or snow)
qa_class_landsat <- function(v) {
  v <- as.integer(v)
  out <- rep(2L, length(v))
  out[!is.na(v) & bitwAnd(v, 768L) == 768L] <- 1L        # QA_PIXEL bits 8-9: high-confidence cloud
  out[is.na(v) | bitwAnd(v, 1L) == 1L] <- 0L              # bit 0: fill
  out
}
qa_class_s2 <- function(v) {
  v <- as.integer(v)
  out <- rep(2L, length(v))
  out[v %in% c(3L, 8L, 9L, 10L)] <- 1L                   # SCL cloud shadow, cloud medium/high, cirrus
  out[is.na(v) | v == 0L] <- 0L                           # SCL no data
  out
}

# One acquisition: read the QA band of each of its tiles on the AOI grid and decide. Self-contained
# (runs on parallel workers). `urls`: vsicurl URLs of the QA band per tile; `ids`: item ids.
# `coarse`: read at this resolution (AOI CRS units) through GDAL warp, which takes the internal
# overview of the cloud-optimised GeoTIFF nearest to it: one or two blocks (often a single HTTP
# request) instead of the full-resolution blocks of the AOI. Only valid if the overviews were made by
# nearest neighbour (averaged bit flags are meaningless): `check_bits` (Landsat QA_PIXEL) then tests
# the values - an odd value other than 1 (fill) cannot occur in QA_PIXEL, where only a few dozen
# distinct values occur, but about half of averaged values are odd and they take many values - and the
# acquisition is read again at full resolution if more than 0.1 % are odd or there are over 150 values.
# `fill_value`: the QA value of no data. `dst_nodata`: the value written outside the tile, which must
# not occur in the QA band and must classify as no data (65535: bit 0 set). It must not be the fill
# value itself: the USGS QA_PIXEL files do not declare 1 as no data, and GDAL then rewrites every
# fill pixel 1 to 0, which reads as clear.
screen_one_acquisition <- function(urls, ids, cls, exte, reso, crs_wkt, max_retries = 3, prio = NULL,
                                   coarse = NULL, fill_value = 1, check_bits = FALSE, dst_nodata = 65535) {
  cloud_gdal_env()
  e <- unname(as.vector(terra::ext(exte)))
  read_full <- function(u, template) {
    r <- terra::rast(u)
    cut_ext <- terra::ext(terra::project(terra::as.polygons(terra::ext(template), crs = terra::crs(template)),
                                         terra::crs(r))) + 2 * terra::res(r)[1]
    rc <- terra::crop(r, cut_ext, snap = "out")
    terra::values(terra::project(rc, template, method = "near"), mat = FALSE)
  }
  read_coarse <- function(u) {
    f <- tempfile(fileext = ".tif"); on.exit(unlink(f), add = TRUE)
    sf::gdal_utils("warp", u, f, quiet = TRUE,
                   options = c("-t_srs", crs_wkt, "-te", e[1], e[3], e[2], e[4], "-tr", coarse, coarse,
                               "-r", "near", "-dstnodata", dst_nodata, "-overwrite"))
    v <- terra::values(terra::rast(f), mat = FALSE)
    if (check_bits) {
      w <- v[!is.na(v) & v != fill_value]
      if (length(w) && (mean(w %% 2 == 1) > 0.001 || length(unique(w)) > 150)) stop("snowman_overview_not_nearest")
    }
    v
  }
  last_err <- NA_character_; state <- NA_character_; n_reads <- 0L; n_fail <- 0L; t_start <- Sys.time()
  run <- function(coarse) {
    if (is.null(coarse)) {
      template <- terra::rast(extent = terra::ext(e), resolution = reso, crs = crs_wkt)
      n <- terra::ncell(template)
    }
    # one band: read again only when that can help (see read_bands()). NULL if it cannot be read (`state`: NETWORK or BROKEN)
    read1 <- function(u) {
      net <- 0L; fails <- 0L
      repeat {
        n_reads <<- n_reads + 1L
        v <- gdal_try(if (is.null(coarse)) read_full(u, template) else read_coarse(u))
        if (!is_failure(v)) return(cls(v))
        if (grepl("snowman_overview_not_nearest", v)) stop("snowman_overview_not_nearest")
        n_fail <<- n_fail + 1L; last_err <<- short_message(v)
        # a tile that does not reach the AOI at all cannot be cropped: no data, not a failure
        if (is.null(coarse) && grepl(no_overlap_text, v, ignore.case = TRUE)) return(rep(0L, n))
        a <- if (says_network(v)) "network" else archive_answer(sub("^/vsicurl\\?.*&url=", "", u))$state
        if (a == "network") net <- net + 1L else fails <- fails + 1L
        if (a == "broken" || fails >= 3L) { state <<- "BROKEN"; return(NULL) }
        if (net >= max_retries) { state <<- "NETWORK"; return(NULL) }
        if (a == "network") backoff_wait(net) else if (fails > 1L) nap(2)
        forget_files(u)
      }
    }
    # tiles in order of their catalogue overlap with the AOI (largest first); reading stops once the AOI
    # is covered with data, so a second row or tile is read only where the first leaves a gap
    ord <- if (is.null(prio)) seq_along(urls) else order(-prio)
    covered <- NULL; clear <- NULL; need <- character(0)
    for (j in ord) {
      x <- read1(urls[j])
      if (is.null(x)) return(list(ok = FALSE, ids = ids, need = ids, fill = NA_real_, cloud = NA_real_, clear = NA_real_,
                                  coarse = FALSE, err = last_err, state = state))
      if (is.null(covered)) { covered <- rep(FALSE, length(x)); clear <- covered }
      add <- x > 0L & !covered
      if (sum(add) >= max(1, 0.001 * length(x))) {
        need <- c(need, ids[j])
        covered <- covered | x > 0L
        clear <- clear | x == 2L
      }
      if (mean(covered) >= 0.999) break
    }
    list(ok = TRUE, ids = ids, need = need, fill = mean(!covered), cloud = mean(covered & !clear),
         clear = mean(clear), coarse = !is.null(coarse))
  }
  out <- if (is.null(coarse) || coarse <= reso) run(NULL) else
    tryCatch(run(coarse), error = function(err) {
      if (grepl("snowman_overview_not_nearest", conditionMessage(err))) run(NULL) else stop(err)
    })
  out$secs <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
  out$reads <- n_reads; out$failed_reads <- n_fail
  if (is.null(out$err)) out$err <- if (n_fail) last_err else NA_character_
  out
}

# All acquisitions, in parallel, by a pool of `workers` workers (NULL: the current future plan). The reads wait on the network,
# not the CPU, so more workers than cores help. When many reads in a row fail because of the archive, the run waits for it
# (`rounds$watch`), and the acquisitions that failed are read once more at the end. One that cannot be read stays unscreened
# (it is downloaded and checked as before). features: STAC items; acq: acquisition key per item; qa_url: function(item) ->
# vsicurl URL of its QA band. Returns a data frame per acquisition (acq, ok, fill, cloud, clear) with the attributes "need" (ids
# of the tiles needed) and "gave_up" (TRUE: the archive did not come back, the acquisitions that are not ok were not tried).
screen_acquisitions <- function(features, acq, qa_url, cls, exte, reso, crs_wkt, label = "scene", prio = NULL,
                                coarse = NULL, fill_value = 1, check_bits = FALSE, workers = NULL, log_file = NULL,
                                rounds = list()) {
  ids <- vapply(features, function(x) as.character(x$id), character(1))
  urls <- vapply(features, function(x) tryCatch(qa_url(x), error = function(e) NA_character_), character(1))
  groups <- split(seq_along(features), acq)
  if (is.null(prio)) prio <- rep(0, length(features))
  jobs <- lapply(groups, function(ix) list(urls = urls[ix], ids = ids[ix], prio = prio[ix]))
  if (!is.null(workers) && workers != future::nbrOfWorkers()) {
    restore <- use_workers(workers, network = TRUE)
    on.exit(restore(), add = TRUE)
  }
  k <- future::nbrOfWorkers(); watch <- if (is.null(rounds$watch)) new_watch() else rounds$watch
  message("Checking the AOI for clear sky in ", length(jobs), " acquisition(s) (", length(features), " ", label,
          "(s)) from their QA band only", if (!is.null(coarse) && coarse > reso) paste0(", at ", coarse, " m"),
          ", ", k, " worker(s)")
  unscreened <- function(j, state = NA_character_, err = NA_character_)
    list(ok = FALSE, ids = j$ids, need = j$ids, fill = NA_real_, cloud = NA_real_, clear = NA_real_, coarse = FALSE, state = state, err = err)
  t0 <- Sys.time(); t_msg <- t0; res <- vector("list", length(jobs)); recent <- character(0); ndone <- 0L; stopped <- FALSE
  sone <- screen_one_acquisition
  # jobs of a few acquisitions each; the globals are given explicitly: letting future search the
  # expression for them took up to seconds per job in RStudio sessions and left the workers idle
  screen_pass <- function(todo) {
    per_job <- max(1L, min(4L, ceiling(length(todo) / (8L * k))))
    chunks <- split(todo, ceiling(seq_along(todo) / per_job))
    launch <- function(ci) {
      future::future(lapply(js, function(j) sone(j$urls, j$ids, cls, exte, reso, crs_wkt, prio = j$prio, coarse = coarse,
                                                 fill_value = fill_value, check_bits = check_bits)),
                     globals = list(js = jobs[chunks[[ci]]], sone = sone, cls = cls, exte = exte, reso = reso,
                                    crs_wkt = crs_wkt, coarse = coarse, fill_value = fill_value, check_bits = check_bits),
                     packages = c("snowman", "terra", "sf"), seed = TRUE)
    }
    done <- function(ci, v) {
      ix <- chunks[[ci]]
      if (inherits(v, "error") || length(v) != length(ix))
        v <- lapply(ix, function(i) unscreened(jobs[[i]], "ERROR", if (inherits(v, "error")) short_message(conditionMessage(v)) else NA_character_))
      for (m in seq_along(ix)) res[[ix[m]]] <<- v[[m]]
      recent <<- c(recent, vapply(v, function(r) if (isTRUE(r$ok)) "OK" else if (is.null(r$state) || is.na(r$state)) "ERROR" else r$state, ""))
      ndone <<- ndone + length(ix)
      x <- utils::tail(recent, 4L * k)
      if (length(x) >= 4L * k && !any(x == "NETWORK")) calm_down(watch)
      progress()
    }
    many_fail <- function() { x <- utils::tail(recent, max(4L, 2L * k)) == "NETWORK"; sum(x) >= 3 && mean(x) >= 0.5 }
    # nothing readable at all, but not because of the archive (URL signing, GDAL settings): stop early and say why, instead of
    # trying every acquisition; the rest is downloaded as before (where the same error will show)
    nothing <- function() length(recent) >= 2L * k && length(recent) >= 20L && ndone < length(jobs) && !any(recent %in% c("OK", "NETWORK"))
    resume <- function() {
      if (nothing()) {
        message("  none of the first ", ndone, " acquisitions could be read; the check is stopped. Error: ", common_error())
        stopped <<- TRUE
        return(FALSE)
      }
      ok <- which(vapply(res, function(r) isTRUE(r$ok), NA))
      bad <- which(vapply(res, function(r) identical(r$state, "NETWORK"), NA))
      href <- sub("^/vsicurl\\?.*&url=", "", jobs[[if (length(ok)) ok[length(ok)] else bad[1]]]$urls[1])
      go <- wait_for_archive(watch, href, busy = archive_answer(href)$state != "network")
      recent <<- character(0)
      go
    }
    length(run_pool(seq_along(chunks), launch, done, function() many_fail() || nothing(), resume)) == 0
  }
  common_error <- function() {
    e <- unlist(lapply(res, function(r) if (is.null(r$err) || is.na(r$err)) NULL else r$err))
    if (length(e)) substr(names(sort(table(e), decreasing = TRUE))[1], 1, 300) else "unknown"
  }
  progress <- function() {
    if (as.numeric(difftime(Sys.time(), t_msg, units = "secs")) < 60 && ndone < length(jobs)) return(invisible(NULL))
    t_msg <<- Sys.time()
    got <- res[!vapply(res, is.null, logical(1))]
    secs <- vapply(got, function(r) if (is.null(r$secs)) NA_real_ else r$secs, numeric(1))
    nfail <- vapply(got, function(r) if (is.null(r$failed_reads)) 0L else as.integer(r$failed_reads), integer(1))
    message(sprintf("  %d of %d acquisitions checked (%.1f min); per acquisition median %.1f s, max %.0f s; %d with failed reads",
                    min(ndone, length(jobs)), length(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins")),
                    stats::median(secs, na.rm = TRUE), suppressWarnings(max(secs, na.rm = TRUE)), sum(nfail > 0)))
    if (any(nfail > 0)) message("    most common error: ", common_error())
  }
  all_done <- screen_pass(seq_along(jobs))
  again <- which(vapply(res, function(r) !is.null(r) && !isTRUE(r$ok) && r$state %in% c("NETWORK", "ERROR"), NA))
  if (all_done && length(again)) {
    message("  ", length(again), " acquisition(s) are read again")
    recent <- character(0)
    all_done <- screen_pass(again)
  }
  for (i in which(vapply(res, is.null, logical(1)))) res[[i]] <- unscreened(jobs[[i]], if (stopped) "ERROR" else "NETWORK")
  if (!is.null(coarse) && coarse > reso) {
    nf <- sum(vapply(res, function(r) isTRUE(r$ok) && !isTRUE(r$coarse), logical(1)))
    if (nf) message("  ", nf, " acquisition(s) read at full resolution (their overviews are not nearest-neighbour)")
  }
  out <- data.frame(acq = names(groups), ok = vapply(res, `[[`, logical(1), "ok"),
                    fill = vapply(res, `[[`, numeric(1), "fill"), cloud = vapply(res, `[[`, numeric(1), "cloud"),
                    clear = vapply(res, `[[`, numeric(1), "clear"), stringsAsFactors = FALSE)
  attr(out, "need") <- unlist(lapply(res, `[[`, "need"))
  attr(out, "gave_up") <- !all_done && !stopped
  if (!is.null(log_file)) {
    num <- function(r, k) if (is.null(r[[k]])) NA_real_ else as.numeric(r[[k]])
    lg <- data.frame(acq = names(groups), ok = out$ok, clear = out$clear,
                     secs = vapply(res, num, numeric(1), "secs"), reads = vapply(res, num, numeric(1), "reads"),
                     failed_reads = vapply(res, num, numeric(1), "failed_reads"),
                     coarse = vapply(res, function(r) isTRUE(r$coarse), logical(1)),
                     error = vapply(res, function(r) if (is.null(r$err)) NA_character_ else substr(r$err, 1, 500), character(1)))
    try(utils::write.csv(lg, log_file, row.names = FALSE), silent = TRUE)
  }
  out
}

# Internal: GDAL settings for reading cloud-optimised GeoTIFFs over HTTP (set in each worker before
# the first read). Without them, every file opened makes extra requests: a directory listing and
# probes for side-car files (.aux.xml, .ovr, .msk) that do not exist on the Planetary Computer, and the
# header is read in small pieces. Values already set by the user are kept.
cloud_gdal_env <- function() {
  # CPL_VSIL_CURL_ALLOWED_EXTENSIONS must not be set: GDAL tests the extension on the text before the
  # first "?", which for the option form used here (/vsicurl?pc_url_signing=yes&...&url=...) is
  # "/vsicurl", so every file "does not exist". Earlier versions of snowman set it in the session:
  # that value is removed.
  if (identical(Sys.getenv("CPL_VSIL_CURL_ALLOWED_EXTENSIONS"), ".tif,.TIF,.tiff,.TIFF"))
    Sys.unsetenv("CPL_VSIL_CURL_ALLOWED_EXTENSIONS")
  opts <- c(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR",
            GDAL_INGESTED_BYTES_AT_OPEN = "65536",
            GDAL_HTTP_MERGE_CONSECUTIVE_RANGES = "YES",
            GDAL_HTTP_MULTIPLEX = "YES",
            GDAL_HTTP_VERSION = "2",
            VSI_CACHE = "TRUE",
            # a server that does not answer, or sends almost nothing for half a minute, counts as out of reach (GDAL's default
            # is to wait for ever)
            GDAL_HTTP_CONNECTTIMEOUT = "20",
            GDAL_HTTP_MAX_RETRY = "3",
            GDAL_HTTP_RETRY_DELAY = "2",
            GDAL_HTTP_LOW_SPEED_TIME = "30",
            GDAL_HTTP_LOW_SPEED_LIMIT = "1000")
  if (nzchar(Sys.getenv("SNOWMAN_ARCHIVE"))) opts["VSICURL_PC_SAS_TOKEN_URL"] <- archive_url("/api/sas/v1/token/")
  set <- opts[Sys.getenv(names(opts)) == ""]
  if (length(set)) do.call(Sys.setenv, as.list(set))
  invisible(NULL)
}

# Internal: the scenes of a scene table whose images are in the imagery folder. A table kept from an
# earlier step can list scenes that are gone since (moved away by locate_landsat(), deleted); they are
# left out with a message instead of stopping the step.
present_scenes <- function(image_df, image_dir, what = "continuing") {
  if (!nrow(image_df)) return(image_df)
  ok <- file.exists(file.path(image_dir, image_df$file))
  if (any(!ok)) message(sum(!ok), " scene(s) of image_df have no image in ", image_dir,
                        " (e.g. dropped by locate_landsat()); ", what, " without them. Read the current table with ",
                        "search_image_df() or use the table that locate_landsat() returns.")
  image_df[ok, , drop = FALSE]
}
