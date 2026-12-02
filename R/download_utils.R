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

# Internal: sensor of image files from their names ("landsat", "sentinel2" or NA)
image_sensor <- function(files) {
  b <- basename(files)
  ifelse(grepl("^S2[A-D]_MSIL2A_", b), "sentinel2",
         ifelse(grepl("^L[CETOM]0[1-9]_", b), "landsat", NA_character_))
}

# Internal: Landsat and Sentinel-2 data of a site must be in separate base directories: they use the
# same folders and file names (predictors/ALOSDEM.tif, ESALC.tif, medianindices.tif, ...) on different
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
# A worker that is stopped from outside (killed for memory, interrupted) is not an
# error that FUN can catch: future_lapply() then gives up on the whole round. Such a
# round counts as failed for all its scenes, the workers are restarted and the next
# round tries them again; scenes already written return EXISTS at once, so nothing
# downloaded is lost. `file_fun` (feature -> file name) names the scenes of a failed
# round in the result.
download_rounds <- function(features, FUN, fun_args, retry_rounds = 2, retry_wait = 60,
                            packages = c("sf", "terra", "stringr", "rstac"), file_fun = NULL) {
  empty <- dplyr::tibble(file = character(0), status = character(0), attempts = integer(0),
                         message = character(0), round = integer(0))
  if (!length(features)) return(empty)
  name_of <- function(i) {
    if (is.null(file_fun)) return(NA_character_)
    tryCatch(as.character(file_fun(features[[i]])), error = function(e) NA_character_)
  }
  out <- list()
  todo <- seq_along(features)
  for (round in 0:retry_rounds) {
    if (!length(todo)) break
    if (round > 0) {
      message(length(todo), " scene(s) failed; waiting ", retry_wait * round,
              " s before retry round ", round, " of ", retry_rounds)
      Sys.sleep(retry_wait * round)
    }
    res <- tryCatch(
      do.call(future.apply::future_lapply,
              c(list(X = features[todo], FUN = FUN), fun_args,
                list(future.packages = packages, future.seed = TRUE,
                     future.scheduling = if (length(todo) > 20) 10 else 1))),
      FutureInterruptError = function(e) e, FutureError = function(e) e)
    if (inherits(res, c("FutureInterruptError", "FutureError"))) {
      msg <- strsplit(conditionMessage(res), "\n")[[1]][1]
      message("A parallel worker stopped (", substr(msg, 1, 200), "); the unfinished scenes of this round ",
              "are tried again", if (round < retry_rounds) " in the next round" else " on the next run",
              " (downloaded scenes are kept). Fewer workers use less memory.")
      # new workers for the current plan (a dead worker is not replaced otherwise): switch to
      # sequential, which stops the old ones, and set the same plan again
      cur <- future::plan("list")
      try({
        future::plan(future::sequential)
        future::plan(cur)
      }, silent = TRUE)
      res <- dplyr::tibble(file = vapply(todo, name_of, character(1)), status = "ERROR",
                           attempts = 0L, message = substr(paste("worker stopped:", msg), 1, 500))
    } else {
      res <- dplyr::bind_rows(res)
    }
    res$round <- round
    res$feature <- todo
    out[[length(out) + 1]] <- res
    todo <- todo[res$status == "ERROR"]
  }
  res <- dplyr::bind_rows(out)
  # one row per scene: its last attempt (by feature, as a failed round may not know the file names)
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
  files <- unique(c(on_disk, fin$file, if (!is.null(rej) && "file" %in% names(rej)) rej$file))
  if (!length(files)) return(character(0))
  fill <- if (!is.null(fin) && "fill_proportion" %in% names(fin)) {
    suppressWarnings(as.numeric(fin$fill_proportion))[match(files, fin$file)]
  } else rep(NA_real_, length(files))
  open <- files %in% on_disk & !files %in% rej$file & !is.na(fill) & fill >= fill_tol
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
