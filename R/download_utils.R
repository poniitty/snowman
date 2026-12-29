# ==========================================================================
# Internal helpers shared by extract_landsat() and extract_sentinel2():
# STAC searches with retries, bookkeeping of known scenes, download rounds with
# retries, and the download log.
#
# Scenes are identified by a "scene group": satellite + orbit unit (Landsat WRS
# path / Sentinel-2 MGRS tile) + acquisition date. Same-date images of one group
# are mosaicked into one file, so a group corresponds to one output image.
# ==========================================================================

# Internal: wait before a retry, growing exponentially, with jitter so that many
# parallel workers do not retry at the same moment.
backoff_wait <- function(attempt, base = 5, cap = 300) {
  Sys.sleep(min(cap, base * 2^(attempt - 1)) * stats::runif(1, 0.75, 1.25))
}

# Internal: run a STAC request (a function without arguments) with retries.
# Rate-limited or failed requests are retried with growing waits; the last error
# is raised, so a failed search stops the function instead of returning nothing.
stac_with_retry <- function(request, max_retries = 6, label = "STAC request") {
  for (i in seq_len(max_retries)) {
    res <- try(request(), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    if (i == max_retries) stop(label, " failed after ", max_retries, " attempts: ", as.character(res))
    message(label, " failed (attempt ", i, "), retrying: ", trimws(as.character(res)))
    backoff_wait(i, base = 10)
  }
}

# Internal: STAC search over the whole period, following the API's paging
# (no limit of 1000 items).
stac_search_all <- function(collection, aoi, start_date, end_date, max_retries = 6) {
  s_obj <- rstac::stac("https://planetarycomputer.microsoft.com/api/stac/v1/")
  bb <- sf::st_bbox(sf::st_transform(aoi, 4326))
  stac_with_retry(function() {
    s_obj %>%
      rstac::stac_search(collections = collection, bbox = as.numeric(bb),
                         datetime = stac_datetime(start_date, end_date), limit = 1000) %>%
      rstac::get_request() %>%
      rstac::items_fetch(progress = FALSE)
  }, max_retries = max_retries, label = paste("STAC search", collection))
}

# Internal: does the image archive answer? One small request, tried twice. stac_with_retry() goes on for five minutes,
# which is right for a busy archive, but not once per scene on a computer without a connection.
archive_reachable <- function(wait = 5) {
  ask <- function() tryCatch({
    rstac::get_request(rstac::stac("https://planetarycomputer.microsoft.com/api/stac/v1/"))
    TRUE
  }, error = function(e) FALSE)
  ask() || { Sys.sleep(wait); ask() }
}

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

# Internal: download features in parallel, then retry the failed ones in further
# rounds after a pause (throttling is usually temporary). FUN returns a one-row
# tibble (file, status, attempts, message) per feature. Scenes with a damaged band
# on the server (status BROKEN) are not retried in further rounds.
#
# Each round runs in batches of a few scenes per worker, with a progress message per batch. A worker
# that dies (a crash in GDAL/curl, killed from outside, a lost socket) is not an error that FUN can
# catch: future_lapply() then gives up on its whole call. With batches only that batch is lost: its
# scenes count as failed for this round, the workers are restarted (explicitly, with the same number
# of workers, and the restart is reported) and the round goes on with the next batch. Scenes already
# written return EXISTS at once in a later round, so nothing downloaded is lost. After
# `max_worker_failures` lost batches in a row the rest of the run goes on with half the workers.
# `file_fun` (feature -> file name) names the scenes of a lost batch in the result.
download_rounds <- function(features, FUN, fun_args, retry_rounds = 2, retry_wait = 60,
                            packages = c("sf", "terra", "stringr", "rstac"), file_fun = NULL,
                            per_worker = 4, max_worker_failures = 3) {
  empty <- dplyr::tibble(file = character(0), status = character(0), attempts = integer(0),
                         message = character(0), round = integer(0))
  if (!length(features)) return(empty)
  name_of <- function(i) {
    if (is.null(file_fun)) return(NA_character_)
    tryCatch(as.character(file_fun(features[[i]])), error = function(e) NA_character_)
  }
  n_workers <- future::nbrOfWorkers()
  restart_workers <- function(n) {
    ok <- tryCatch({
      future::plan(future::sequential)                # stops the old workers
      if (n > 1) start_parallel_plan(n)
      TRUE
    }, error = function(e) { message("  could not restart the workers: ", conditionMessage(e)); FALSE })
    if (!ok || future::nbrOfWorkers() < n) {
      message("  continuing sequentially")
      future::plan(future::sequential); n <- 1L
    } else message("  restarted ", n, " worker(s)")
    n
  }
  run_batch <- function(idx) {
    tryCatch(
      dplyr::bind_rows(do.call(future.apply::future_lapply,
                               c(list(X = features[idx], FUN = FUN), fun_args,
                                 list(future.packages = packages, future.seed = TRUE, future.scheduling = 1)))),
      error = function(e) e)
  }
  out <- list()
  todo <- seq_along(features)
  fails_in_row <- 0L
  for (round in 0:retry_rounds) {
    if (!length(todo)) break
    if (round > 0) {
      message(length(todo), " scene(s) failed; waiting ", retry_wait * round,
              " s before retry round ", round, " of ", retry_rounds)
      Sys.sleep(retry_wait * round)
    }
    bsize <- max(1L, n_workers * per_worker)
    batches <- split(todo, ceiling(seq_along(todo) / bsize))
    t0 <- Sys.time(); done <- 0L; n_ok <- 0L
    res_round <- list()
    for (bi in seq_along(batches)) {
      idx <- batches[[bi]]
      res <- run_batch(idx)
      if (inherits(res, "error")) {
        msg <- strsplit(conditionMessage(res), "\n")[[1]][1]
        message("A parallel worker stopped in batch ", bi, " of ", length(batches), " (", substr(msg, 1, 300),
                "); its ", length(idx), " scene(s) are tried again later (downloaded scenes are kept).")
        res <- dplyr::tibble(file = vapply(idx, name_of, character(1)), status = "ERROR",
                             attempts = 0L, message = substr(paste("worker stopped:", msg), 1, 500))
        fails_in_row <- fails_in_row + 1L
        if (fails_in_row >= max_worker_failures && n_workers > 1) {
          n_workers <- max(1L, n_workers %/% 2L)
          message("  ", fails_in_row, " batches lost in a row: going on with ", n_workers, " worker(s)")
          fails_in_row <- 0L
        }
        n_workers <- restart_workers(n_workers)
        bsize_new <- max(1L, n_workers * per_worker)
        if (bsize_new != bsize && bi < length(batches)) {     # re-split what is left of the round
          rest <- unlist(batches[(bi + 1):length(batches)])
          batches <- c(batches[seq_len(bi)], split(rest, ceiling(seq_along(rest) / bsize_new)))
          bsize <- bsize_new
        }
      } else {
        fails_in_row <- 0L
      }
      res$feature <- idx
      res_round[[length(res_round) + 1]] <- res
      done <- done + length(idx); n_ok <- n_ok + sum(res$status %in% c("SUCCESS", "EXISTS"))
      if (length(batches) > 1) {
        el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
        message(sprintf("  round %d: %d of %d scene(s) done (%d ok), %.1f min, about %.0f min left", round, done,
                        length(todo), n_ok, el, el / done * (length(todo) - done)))
      }
    }
    res <- dplyr::bind_rows(res_round)
    res$round <- round
    out[[length(out) + 1]] <- res
    todo <- res$feature[res$status == "ERROR"]
  }
  res <- dplyr::bind_rows(out)
  # one row per scene: its last attempt (by feature, as a lost batch may not know the file names)
  res <- res %>% dplyr::group_by(feature) %>% dplyr::slice_tail(n = 1) %>% dplyr::ungroup()
  res$feature <- NULL
  res
}

# Internal: append the outcome of this run's downloads to <image_dir>/download_log.csv
write_download_log <- function(res, image_dir) {
  if (is.null(res) || !nrow(res)) return(invisible(NULL))
  res$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  f <- file.path(image_dir, "download_log.csv")
  readr::write_csv(res[, c("time", "file", "status", "attempts", "round", "message")], f, append = file.exists(f))
  invisible(NULL)
}

# Internal: summary message (and warning for failures) after the downloads
report_downloads <- function(res, n_known, image_dir) {
  if (is.null(res)) res <- dplyr::tibble(status = character(0))
  n_ok <- sum(res$status %in% c("SUCCESS", "EXISTS")); n_err <- sum(res$status == "ERROR")
  n_broken <- sum(res$status == "BROKEN")
  message("Scenes: ", n_known, " known from earlier runs, ", n_ok, " downloaded, ", n_err, " failed",
          if (n_broken) paste0(", ", n_broken, " with a damaged band on the server") else "")
  if (n_err + n_broken > 0)
    warning(n_err + n_broken, " scene(s) could not be downloaded (see ", file.path(image_dir, "download_log.csv"),
            "). They are attempted again when the function is run again.", call. = FALSE)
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
closed_acquisitions <- function(image_dir, final_csv, rejected_csv, acq_of, fill_tol = 0.005) {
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
  s_obj <- rstac::stac("https://planetarycomputer.microsoft.com/api/stac/v1/")
  it_obj <- stac_with_retry(function() {
    s_obj %>% rstac::stac_search(collections = collection, bbox = bb, limit = 1000) %>% rstac::get_request()
  }, label = paste("STAC search", collection))
  urls <- unique(unlist(lapply(it_obj$features, function(ft) {
    u <- make_vsicurl_url_dem(sort(rstac::assets_url(ft)), collection)
    u[endsWith(u, pattern)]
  })))
  if (length(urls) == 0) stop("No ", collection, " tiles found for the area")
  vrt_file <- tempfile("dem_", tmp_dir, ".vrt"); dem_file <- tempfile("dem_", tmp_dir, ".tif")
  on.exit(unlink(c(vrt_file, dem_file)), add = TRUE)
  # "-resolution highest": tiles north of 50 N (Copernicus) / 60 N (ALOS) have coarser longitude spacing
  sf::gdal_utils("buildvrt", source = urls, destination = vrt_file,
                 options = c("-resolution", "highest", "-srcnodata", nodata, "-vrtnodata", nodata))
  sf::gdal_utils("warp", source = vrt_file, destination = dem_file,
                 options = c("-t_srs", crs_wkt, "-te", as.character(te), "-tr", c(30, 30),
                             "-r", "bilinear", "-dstnodata", "-9999", "-overwrite"))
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
    gdal_msgs <- character(0)
    withCallingHandlers(sf::gdal_utils("warp", u, f, quiet = TRUE,
                   options = c("-t_srs", crs_wkt, "-te", e[1], e[3], e[2], e[4], "-tr", coarse, coarse,
                               "-r", "near", "-dstnodata", dst_nodata, "-overwrite")),
      warning = function(w) { gdal_msgs <<- c(gdal_msgs, conditionMessage(w)); invokeRestart("muffleWarning") },
      error = function(e) {
        # sf reports only "an error occured": opening the file with terra gives GDAL's reason
        why <- tryCatch({ terra::rast(u); "the file opens with terra" }, error = function(e2) conditionMessage(e2))
        stop(paste(c(conditionMessage(e), utils::tail(gdal_msgs, 2), why), collapse = " | "), call. = FALSE)
      })
    v <- terra::values(terra::rast(f), mat = FALSE)
    if (check_bits) {
      w <- v[!is.na(v) & v != fill_value]
      if (length(w) && (mean(w %% 2 == 1) > 0.001 || length(unique(w)) > 150)) stop("snowman_overview_not_nearest")
    }
    v
  }
  last_err <- NA_character_; n_reads <- 0L; n_fail <- 0L; t_start <- Sys.time()
  run <- function(coarse) {
    if (is.null(coarse)) {
      template <- terra::rast(extent = terra::ext(e), resolution = reso, crs = crs_wkt)
      n <- terra::ncell(template)
    }
    read1 <- function(u) {
      for (k in seq_len(max_retries)) {
        n_reads <<- n_reads + 1L
        v <- try(if (is.null(coarse)) read_full(u, template) else read_coarse(u), silent = TRUE)
        if (inherits(v, "try-error")) {
          n_fail <<- n_fail + 1L
          last_err <<- trimws(as.character(v))
        }
        if (!inherits(v, "try-error")) return(cls(v))
        if (grepl("snowman_overview_not_nearest", as.character(v))) stop("snowman_overview_not_nearest")
        # a tile that does not reach the AOI at all cannot be cropped: no data, not a failure
        if (is.null(coarse) && grepl("do not overlap|no overlap|extents do not", as.character(v), ignore.case = TRUE))
          return(rep(0L, n))
        if (k < max_retries) Sys.sleep(5 * 2^(k - 1) * stats::runif(1, 0.75, 1.25))
      }
      NULL
    }
    # tiles in order of their catalogue overlap with the AOI (largest first); reading stops once the AOI
    # is covered with data, so a second row or tile is read only where the first leaves a gap
    ord <- if (is.null(prio)) seq_along(urls) else order(-prio)
    covered <- NULL; clear <- NULL; need <- character(0)
    for (j in ord) {
      x <- read1(urls[j])
      if (is.null(x)) return(list(ok = FALSE, ids = ids, need = ids, fill = NA_real_, cloud = NA_real_, clear = NA_real_,
                                  coarse = FALSE, err = last_err))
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

# All acquisitions, in parallel. A pool of `workers` workers (NULL: the current future plan) is kept
# busy: a new acquisition starts as soon as one is done, so a slow read or a retry holds up only its
# own worker. The reads wait on the network, not the CPU, so more workers than cores help. A worker
# that stops leaves its acquisition unscreened (downloaded and checked as before); the pool is
# restarted, and after three restarts the rest is left unscreened. features: STAC items; acq:
# acquisition key per item; qa_url: function(item) -> vsicurl URL of its QA band. Returns a data frame
# per acquisition (acq, ok, fill, cloud, clear) with attribute "need": ids of the tiles needed.
screen_acquisitions <- function(features, acq, qa_url, cls, exte, reso, crs_wkt, label = "scene", prio = NULL,
                                coarse = NULL, fill_value = 1, check_bits = FALSE, workers = NULL, log_file = NULL) {
  ids <- vapply(features, function(x) as.character(x$id), character(1))
  urls <- vapply(features, function(x) tryCatch(qa_url(x), error = function(e) NA_character_), character(1))
  groups <- split(seq_along(features), acq)
  if (is.null(prio)) prio <- rep(0, length(features))
  jobs <- lapply(groups, function(ix) list(urls = urls[ix], ids = ids[ix], prio = prio[ix]))
  if (!is.null(workers) && workers != future::nbrOfWorkers()) {
    restore <- use_workers(workers)
    on.exit(restore(), add = TRUE)
  }
  k <- future::nbrOfWorkers()
  message("Checking the AOI for clear sky in ", length(jobs), " acquisition(s) (", length(features), " ", label,
          "(s)) from their QA band only", if (!is.null(coarse) && coarse > reso) paste0(", at ", coarse, " m"),
          ", ", k, " worker(s)")
  unscreened <- function(j) list(ok = FALSE, ids = j$ids, need = j$ids, fill = NA_real_, cloud = NA_real_,
                                 clear = NA_real_, coarse = FALSE)
  t0 <- Sys.time(); t_msg <- t0; res <- vector("list", length(jobs))
  # jobs of a few acquisitions each; the globals are given explicitly: letting future search the
  # expression for them took up to seconds per job in RStudio sessions and left the workers idle
  per_job <- max(1L, min(4L, ceiling(length(jobs) / (8L * k))))
  chunks <- split(seq_along(jobs), ceiling(seq_along(jobs) / per_job))
  sone <- screen_one_acquisition
  pending <- list(); nxt <- 1L; ndone <- 0L; restarts <- 0L
  launch <- function(ci) {
    future::future(lapply(js, function(j) sone(j$urls, j$ids, cls, exte, reso, crs_wkt, prio = j$prio, coarse = coarse,
                                               fill_value = fill_value, check_bits = check_bits)),
                   globals = list(js = jobs[chunks[[ci]]], sone = sone, cls = cls, exte = exte, reso = reso,
                                  crs_wkt = crs_wkt, coarse = coarse, fill_value = fill_value, check_bits = check_bits),
                   packages = c("snowman", "terra", "sf"), seed = TRUE)
  }
  store <- function(ci, v) {
    ix <- chunks[[ci]]
    if (inherits(v, "error") || length(v) != length(ix)) for (i in ix) res[[i]] <<- unscreened(jobs[[i]])
    else for (m in seq_along(ix)) res[[ix[m]]] <<- v[[m]]
    ndone <<- ndone + length(ix)
  }
  while (ndone < length(jobs)) {
    while (length(pending) < k && nxt <= length(chunks)) {
      f <- tryCatch(launch(nxt), error = function(e) e)
      if (inherits(f, "error")) store(nxt, f) else pending[[as.character(nxt)]] <- f
      nxt <- nxt + 1L
    }
    if (!length(pending)) next
    done <- vapply(pending, future::resolved, logical(1))
    if (!any(done)) { Sys.sleep(0.05); next }
    broken <- FALSE
    for (nm in names(pending)[done]) {
      v <- tryCatch(future::value(pending[[nm]]), error = function(e) e)
      broken <- broken || inherits(v, "FutureError")
      store(as.integer(nm), v)
      pending[[nm]] <- NULL
    }
    if (broken) {                                   # a worker stopped: collect the others, restart the pool
      for (nm in names(pending)) store(as.integer(nm), tryCatch(future::value(pending[[nm]]), error = function(e) e))
      pending <- list(); restarts <- restarts + 1L
      if (restarts > 3) {
        rest <- unlist(chunks[seq.int(nxt, length.out = length(chunks) - nxt + 1L)])
        message("  workers keep stopping: the remaining ", length(rest), " acquisition(s) are downloaded without the check")
        for (i in rest) res[[i]] <- unscreened(jobs[[i]])
        ndone <- length(jobs); break
      }
      message("  a worker stopped: restarting the ", k, " workers")
      old <- future::plan(); future::plan(future::sequential); future::plan(old)
    }
    # nothing readable at all (network, URL signing, GDAL settings): stop early and say why, instead
    # of retrying every acquisition; the rest is downloaded as before (where the same error will show)
    if (ndone >= 2L * k && ndone >= 20L && ndone < length(jobs)) {
      got <- res[!vapply(res, is.null, logical(1))]
      if (!any(vapply(got, function(r) isTRUE(r$ok), logical(1)))) {
        errs <- unique(stats::na.omit(vapply(got, function(r) if (is.null(r$err)) NA_character_ else r$err, character(1))))
        message("  none of the first ", ndone, " acquisitions could be read; the check is stopped. Error: ",
                if (length(errs)) substr(errs[1], 1, 400) else "unknown")
        for (nm in names(pending)) tryCatch(future::value(pending[[nm]]), error = function(e) NULL)
        for (i in which(vapply(res, is.null, logical(1)))) res[[i]] <- unscreened(jobs[[i]])
        ndone <- length(jobs); break
      }
    }
    if (as.numeric(difftime(Sys.time(), t_msg, units = "secs")) >= 60 || ndone == length(jobs)) {
      t_msg <- Sys.time()
      got <- res[!vapply(res, is.null, logical(1))]
      secs <- vapply(got, function(r) if (is.null(r$secs)) NA_real_ else r$secs, numeric(1))
      nfail <- vapply(got, function(r) if (is.null(r$failed_reads)) 0L else as.integer(r$failed_reads), integer(1))
      message(sprintf("  %d of %d acquisitions checked (%.1f min); per acquisition median %.1f s, max %.0f s; %d with failed reads",
                      ndone, length(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins")),
                      stats::median(secs, na.rm = TRUE), suppressWarnings(max(secs, na.rm = TRUE)), sum(nfail > 0)))
      errs <- stats::na.omit(vapply(got, function(r) if (is.null(r$err)) NA_character_ else r$err, character(1)))
      if (length(errs)) message("    most common error: ", substr(names(sort(table(errs), decreasing = TRUE))[1], 1, 300))
    }
  }
  if (!is.null(coarse) && coarse > reso) {
    nf <- sum(vapply(res, function(r) isTRUE(r$ok) && !isTRUE(r$coarse), logical(1)))
    if (nf) message("  ", nf, " acquisition(s) read at full resolution (their overviews are not nearest-neighbour)")
  }
  out <- data.frame(acq = names(groups), ok = vapply(res, `[[`, logical(1), "ok"),
                    fill = vapply(res, `[[`, numeric(1), "fill"), cloud = vapply(res, `[[`, numeric(1), "cloud"),
                    clear = vapply(res, `[[`, numeric(1), "clear"), stringsAsFactors = FALSE)
  attr(out, "need") <- unlist(lapply(res, `[[`, "need"))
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
            VSI_CACHE = "TRUE")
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
