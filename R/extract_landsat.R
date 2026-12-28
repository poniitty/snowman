#' Extracts Landsat Imagery
#'
#' This function extracts Landsat imagery that fulfills the specified arguments.
#' It processes the area of interest (AOI), transforms coordinates, and downloads
#' the relevant Landsat scenes.
#'
#' Downloads are robust to temporary throttling by the Planetary Computer: GDAL
#' retries failed HTTP requests (`http_retries`), each scene is attempted up to
#' `max_retries` times with growing waits, and scenes that still fail are retried
#' in up to `retry_rounds` further rounds. Every scene's outcome is appended to
#' `imagery/download_log.csv`; scenes that could not be downloaded are reported
#' in a warning and attempted again when the function is run again.
#'
#' The function can be re-run to update a site (e.g. with a later `end_date`): it
#' downloads only scenes that are not yet known. Known scenes are images on disk,
#' scenes listed in `imagery/lss_final.csv` (also if their images have since been
#' deleted, e.g. after classification) and scenes rejected earlier as too cloudy
#' (`imagery/lss_rejected.csv`, which also lists the acquisitions skipped by the clear-sky screening,
#' see `min_clear`; delete it, or use `force`, to check them again, e.g. with another `min_clear`).
#' Only the newly downloaded images are checked and added to `lss_final.csv`.
#' Images of earlier runs that cover only part of the AOI (a tile or WRS row of their acquisition was
#' not downloaded) are completed on a re-run: the missing parts are downloaded and mosaicked with
#' them, and their old classifications are deleted so that they are classified again.
#'
#' @param aoi An `sf` object or a list containing the area of interest.
#' @param site_name A character string representing the name of the site.
#' @param aoi_size A numeric value representing the size of the AOI in kilometers. Ignored if aoi is a POLYGON.
#' @param start_date A character string representing the start date for the imagery.
#' @param end_date A character string representing the end date for the imagery.
#' @param months A numeric vector representing the months to include (default is all months, so 1:12).
#' @param sats A character string representing the satellite to use (default is Landsat-8 only, so "LC08").
#' @param min_clear Minimum clear proportion of the AOI (default 0.05). Before anything else is
#' downloaded, the QA band (QA_PIXEL) of every WRS row of every acquisition (one satellite pass) is read
#' for the AOI only. Clear = data that is not high-confidence cloud (land, water or snow). An acquisition
#' with less than `min_clear` of the AOI clear in the mosaic of its rows is skipped and recorded in
#' `lss_rejected.csv`, so it is not checked again on a re-run. From the same QA data, the WRS rows
#' needed to cover the AOI are chosen (each needed row adds at least 0.1 % of the AOI with data), and
#' all of them are downloaded. The downloaded images are checked once more with the same measure.
#' NULL: no screening (all acquisitions are downloaded and checked after the download, at 0.1).
#' @param minclouds Optional maximum catalogue cloud cover (%) of the whole scene (default NULL: not
#' used). The catalogue value describes the whole 185 km scene, not the AOI, so the QA screening
#' (`min_clear`) is the better filter; `minclouds` only makes the screening faster by skipping scenes
#' beforehand. It is judged per acquisition: when one of its WRS rows passes, all of them are kept.
#' @param base_landsat_dir A character string representing the base directory for Landsat imagery.
#' @param workers Number of parallel workers for the downloads. Downloads are network-bound, so more
#' workers than cores helps (e.g. twice the cores).
#' @param screen_res Resolution (m) at which the QA band is read for the clear-sky screening (default
#'   120): the internal overview of the cloud-optimised GeoTIFF nearest to it is read, one or two
#'   blocks per file instead of all full-resolution blocks of the AOI. The values are checked for bit
#'   patterns that only averaged overviews give; such acquisitions are read again at full resolution.
#'   NULL or 30: full resolution.
#' @param screen_workers Number of parallel workers for the screening. NULL (default): the download
#'   workers (`workers`). Other values start a separate set of workers, which takes several seconds
#'   per worker; on Roihu 48 workers were slower than 16.
#' @param process_workers Number of workers for checking the images and the coverages after the
#' download, which are CPU- and memory-bound. NULL (default): `workers`, but at most the cores
#' available to the R session (`parallelly::availableCores()`, which respects Slurm allocations).
#' @param temp_dir Directory for terra's temporary files. NULL (default): `temp_terra` in
#' `base_landsat_dir`. On HPC systems the node-local disk (e.g. `Sys.getenv("TMPDIR")`) is faster
#' for these short-lived files.
#' @param data_source A character string representing the data source (currently only option is "rstac").
#' @param force Logical, if TRUE deletes all previously downloaded imagery and the scene tables.
#' @param max_retries Attempts per scene within one round (default 5), with waits of about 5, 10, 20, 40 s.
#' @param retry_rounds Further rounds for scenes that failed in all their attempts (default 2).
#' @param retry_wait Pause in seconds before retry round k is `k * retry_wait` (default 60).
#' @param http_retries,http_retry_delay GDAL's own retries of failed HTTP requests and the initial
#' delay in seconds (GDAL_HTTP_MAX_RETRY, GDAL_HTTP_RETRY_DELAY).
#' @return A tibble containing the metadata of all usable Landsat scenes of the site (the content
#' of `lss_final.csv`), or NULL if there are none. Scenes that could not be downloaded in this run
#' are in `attr(result, "failed")`.
#' @export
#' @import rstac dplyr sf terra lubridate stringr parallel tibble readr future future.apply
extract_landsat <- function(aoi,
                            site_name,
                            aoi_size = 2,
                            start_date = "2020-01-01",
                            end_date = "2024-12-01",
                            months = 1:12,
                            sats = "LC08",
                            minclouds = NULL,
                            min_clear = 0.05,
                            base_landsat_dir,
                            workers = 1,
                            data_source = "rstac",
                            force = FALSE,
                            max_retries = 5,
                            retry_rounds = 2,
                            retry_wait = 60,
                            http_retries = 10,
                            http_retry_delay = 5,
                            process_workers = NULL,
                            screen_res = 120,
                            screen_workers = NULL,
                            temp_dir = NULL) {

  # --- 1. PORTABLE PARALLEL SETUP (Final, Stable Version) ---
  # Check if running inside RStudio/RStudio Server (where multicore is unstable)
  # We use parallelly::supportsMulticore() == FALSE on Linux/Darwin to detect RStudio Server.
  is_rstudio_env <- parallelly::supportsMulticore() == FALSE && Sys.info()['sysname'] %in% c("Linux", "Darwin")

  # Determine how many workers are currently running in the active plan.
  current_plan_workers <- future::nbrOfWorkers()

  if (workers > 1 && current_plan_workers <= 1) {
    oplan <- future::plan()
    os_type <- Sys.info()['sysname']
    if (os_type == "Windows" || is_rstudio_env) {
      future::plan(future::multisession, workers = workers)
      message(paste("Setting parallel plan to 'multisession' (Sockets) with", workers, "workers for cross-platform stability."))
    } else if (os_type %in% c("Linux", "Darwin")) {
      future::plan(future::multicore, workers = workers)
      message(paste("Setting parallel plan to 'multicore' (Forking) with", workers, "workers."))
    }
    # the workers started here are stopped when the function exits (idle workers left running
    # could be reused later for CPU-heavy steps, with more workers than cores)
    on.exit(future::plan(oplan), add = TRUE)
  } else if (workers > 1 && current_plan_workers > 1) {
    message(paste("Reusing existing parallel plan with", current_plan_workers, "workers."))
  } else {
    future::plan(future::sequential)
  }
  # --- END OF SETUP ---

  # Restore the user's global sf and terra settings when the function exits
  old_s2 <- sf::sf_use_s2()
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  old_terra_tmp <- tryCatch(terra::terraOptions(print = FALSE)$tempdir, error = function(e) NULL)
  if (!is.null(old_terra_tmp)) {
    on.exit(terra::terraOptions(tempdir = old_terra_tmp), add = TRUE)
  }

  # --- 2. INPUT VALIDATION & GEOMETRY FIX ---
  utmall <- utm_zones

  suppressWarnings({
    suppressMessages({
      sf::sf_use_s2(FALSE)

      if (inherits(aoi, "sf")) {
        aoi <- sf::st_make_valid(aoi)

        if(st_geometry_type(aoi) == "POINT"){
          aoi_mid <- aoi %>% st_centroid() %>% st_transform(crs = 4326)
        } else if(st_geometry_type(aoi) == "POLYGON"){
          aoi_mid <- aoi %>% st_centroid() %>% st_transform(crs = 4326)
          aoi <- aoi %>% st_transform(crs = 4326)
        } else {
          stop("ERROR: AOI sf object must be POINT or POLYGON")
        }
      } else if (is.list(aoi)) {
        aoi_mid <- as_tibble(aoi) %>% mutate(name = site_name) %>% st_as_sf(coords = c("lon", "lat"), crs = 4326)
        aoi <- aoi_mid
      } else {
        stop("ERROR: AOI must be an sf object or a list")
      }
    })
  })

  # Coordinate Reference System logic
  suppressMessages({
    utm <- utmall[aoi_mid,]
  })
  if (nrow(utm) == 0) utm <- utmall[st_nearest_feature(aoi_mid, utmall),]

  lat <- st_coordinates(aoi_mid)[,"Y"]
  utm$ZONE <- ifelse(nchar(utm$ZONE) == 1, paste0("0", utm$ZONE), utm$ZONE)
  epsg <- as.numeric(ifelse(lat > 0, paste0(326, utm$ZONE), paste0(327, utm$ZONE)))

  if (st_geometry_type(aoi) == "POLYGON") {
    aoi <- aoi %>% st_transform(crs = epsg) %>% mutate(name = site_name)
  } else {
    aoi <- aoi %>% st_transform(crs = epsg) %>% st_buffer(aoi_size * 1000) %>%
      st_bbox() %>% st_as_sfc() %>% st_as_sf() %>% mutate(name = site_name)
  }

  # Guardrail for large AOIs
  if(as.numeric(st_area(aoi)) > 1000e6) stop("ERROR: AOI > $1000km^2. Process in blocks.")

  # --- 3. DIRECTORY & TERRA SETUP ---
  area_landsat_dir <- file.path(base_landsat_dir, site_name, "imagery")
  check_single_sensor(file.path(base_landsat_dir, site_name), "landsat")
  if (!dir.exists(area_landsat_dir)) dir.create(area_landsat_dir, recursive = TRUE)

  my_temp_dir <- snowman_temp_dir(temp_dir, file.path(base_landsat_dir, "temp_terra"))
  terra::terraOptions(tempdir = my_temp_dir)

  if(force){
    unlink(list.files(area_landsat_dir, pattern = "GMT.tif$", full.names = TRUE))
    unlink(file.path(area_landsat_dir, c("lss.csv", "lss_final.csv", "lss_rejected.csv")))
  }
  unlink(list.files(area_landsat_dir, pattern = "\\.part$", full.names = TRUE)) # leftovers of interrupted runs

  # Scenes that need no download (see the function description), and the scene
  # table of earlier runs, to which new scenes are added
  known <- known_groups(area_landsat_dir, "lss_final.csv", "lss_rejected.csv", sensor = "landsat")
  # Acquisitions (satellite, WRS path, date) that need no further rows: all known ones except partial
  # images still on disk, whose missing WRS rows are downloaded and mosaicked with them
  closed_acq <- closed_acquisitions(area_landsat_dir, "lss_final.csv", "lss_rejected.csv",
                                    acq_of = function(f) group_from_file(f, "landsat"))
  disk_files <- list.files(area_landsat_dir, pattern = "GMT.tif$")
  open_files <- disk_files[!group_from_file(disk_files, "landsat") %in% closed_acq]
  open_scenes <- landsat_scene_of_file(open_files)   # their own rows are not downloaded again
  # rows downloaded in earlier runs (also those since mosaicked into another row's file, which keeps the
  # first row's name) and rows the screening found not needed: not tried again. Without this, every
  # re-run downloaded the other rows of acquisitions whose image leaves part of the AOI empty (Landsat 7
  # SLC-off stripes, AOI beyond the footprints) and mosaicked them again (dropping their classification)
  done_scenes <- done_landsat_scenes(area_landsat_dir)
  final_file <- file.path(area_landsat_dir, "lss_final.csv")
  prev_final <- if (file.exists(final_file)) {
    readr::read_csv(final_file, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  } else NULL

  # --- 4. SEARCH & DOWNLOAD ---
  if (data_source == "rstac") {
    dl <- extract_landsat_stac(workers = workers, start_date = start_date, end_date = end_date, months = months,
                               aoi = aoi, site_name = site_name, epsg = epsg, excl_groups = closed_acq,
                               excl_scenes = open_scenes, done_scenes = done_scenes,
                               sats = sats, area_landsat_dir = area_landsat_dir, minclouds = minclouds,
                               min_clear = min_clear, max_retries = max_retries, retry_rounds = retry_rounds, retry_wait = retry_wait,
                               http_retries = http_retries, http_retry_delay = http_retry_delay,
                               screen_res = screen_res, screen_workers = screen_workers)
  }
  gc()
  # acquisitions skipped by the clear-sky screen: recorded as rejected, so they are not checked again
  if (!is.null(dl$rejected) && nrow(dl$rejected) > 0) {
    rej_file <- file.path(area_landsat_dir, "lss_rejected.csv")
    write_csv(dl$rejected, rej_file, append = file.exists(rej_file))
  }
  write_download_log(dl$log, area_landsat_dir)
  if (length(dl$not_needed))
    write_download_log(data.frame(file = dl$not_needed, status = "NOT_NEEDED", attempts = 0L, round = NA_integer_,
                                  message = "adds < 0.1 % of the AOI (QA screening)"), area_landsat_dir)
  report_downloads(dl$log, length(known), area_landsat_dir)
  failed <- if (is.null(dl$log)) NULL else dl$log %>% filter(status %in% c("ERROR", "BROKEN"))

  # lss.csv: catalogue metadata of every downloaded scene (also of those later
  # rejected), accumulated over runs
  meta_cols <- c("id", "file", "DATE_ACQUIRED", "CLOUD_COVER", "SUN_ELEVATION")
  meta <- if (!is.null(dl$meta)) dl$meta %>% mutate(across(everything(), as.character)) else NULL
  if (file.exists(file.path(area_landsat_dir, "lss.csv"))) {
    old_meta <- readr::read_csv(file.path(area_landsat_dir, "lss.csv"), show_col_types = FALSE,
                                col_types = readr::cols(.default = "c"))
    meta <- bind_rows(old_meta[, intersect(meta_cols, names(old_meta))], meta)
  }
  if (!is.null(meta) && nrow(meta) > 0) {
    meta <- meta %>% distinct(file, .keep_all = TRUE)
    write_csv(meta, file.path(area_landsat_dir, "lss.csv"))
  }

  # --- 5. NEW IMAGES: on disk but not yet in the final scene table ---
  tifs <- list.files(area_landsat_dir, pattern = "GMT.tif$")
  new_files <- setdiff(tifs, prev_final$file)
  # Earlier (partial) images of an acquisition with a new WRS row are mosaicked again with it
  if (!is.null(prev_final) && length(new_files) > 0) {
    on_disk <- intersect(prev_final$file, tifs)
    redo <- on_disk[group_from_file(on_disk, "landsat") %in% group_from_file(new_files, "landsat")]
    if (length(redo) > 0) {
      message(length(redo), " earlier image(s) completed with new WRS rows of the same acquisition")
      drop_stale_classifications(area_landsat_dir, redo)
      new_files <- c(new_files, redo)
      prev_final <- prev_final %>% filter(!file %in% redo)
    }
  }
  if (length(new_files) == 0) {
    if (is.null(prev_final)) {
      print("Zero Landsat scenes found or downloaded!")
      return(NULL)
    }
    out <- readr::type_convert(prev_final, col_types = readr::cols())
    attr(out, "failed") <- failed
    return(out)
  }

  lss <- tibble(file = new_files)
  if (!is.null(meta)) lss <- left_join(lss, meta[, intersect(meta_cols, names(meta))], by = "file")
  lss <- parse_landsat_files(lss, site_name)

  # Checking and coverages are CPU- and memory-bound: at most as many workers as cores
  pw <- cpu_workers(if (is.null(process_workers)) workers else process_workers, "checking the images")
  restore_plan <- use_workers(pw)
  on.exit(restore_plan(), add = TRUE, after = FALSE)

  # --- 6. CHECK AND COVERAGES IN ONE PASS (FUTURE APPLY) ---
  # Each new image is opened once: its QA band and band 4 are read for the fill, cloud and clear
  # proportions. An image that cannot be read is deleted; it is not recorded as rejected, so it is
  # downloaded again on the next run.
  t_step <- Sys.time()
  step_done <- function(what) {
    message(sprintf("  %s: %.1f min", what, as.numeric(difftime(Sys.time(), t_step, units = "mins"))))
    t_step <<- Sys.time()
  }
  message("Checking ", nrow(lss), " new image(s) with ", pw, " worker(s)")
  lccs <- future.apply::future_lapply(
    lss$file,
    calc_coverages,
    image_dir = area_landsat_dir,
    future.seed = TRUE,
    future.packages = c("terra", "dplyr"),
    future.scheduling = 5
  ) %>% bind_rows()
  img_remove <- lccs$file[is.na(lccs$fill_proportion)]
  step_done("check and coverages")
  if (length(img_remove) > 0) {
    message(length(img_remove), " unreadable image(s) deleted; they are downloaded again on the next run")
    unlink(file.path(area_landsat_dir, img_remove))
    lss <- lss %>% filter(!file %in% img_remove)
    lccs <- lccs %>% filter(!file %in% img_remove)
  }

  # --- 7. MOSAICKING (PARALLEL: one acquisition per job) ---
  # The WRS rows of one acquisition are mosaicked straight from their files to a temporary file, which
  # then replaces the first row's image (nothing is held in memory). Acquisitions are independent, so
  # they are mosaicked in parallel; their coverages are then computed again.
  lss_d <- lss %>% group_by(date, satid, path) %>% count %>% filter(n > 1) %>% ungroup()
  if (nrow(lss_d) > 0) {
    message("Mosaicking the WRS rows of ", nrow(lss_d), " acquisition(s)")
    groups <- lapply(seq_len(nrow(lss_d)), function(ii)
      (right_join(lss, lss_d %>% slice(ii), by = join_by(satid, path, date)))$file)
    mos <- future.apply::future_lapply(groups, mosaic_rows, image_dir = area_landsat_dir, future.seed = TRUE,
                                       future.packages = "terra", future.scheduling = 5)
    bad <- vapply(mos, function(x) !isTRUE(x), logical(1))
    if (any(bad)) stop("mosaicking failed for ", paste(vapply(groups[bad], `[`, "", 1), collapse = ", "), ": ",
                       as.character(mos[[which(bad)[1]]]), call. = FALSE)
    gone <- unlist(lapply(groups, `[`, -1))
    lss <- lss %>% filter(!file %in% gone)
    redo <- vapply(groups, `[`, "", 1)
    lc2 <- future.apply::future_lapply(redo, calc_coverages, image_dir = area_landsat_dir, future.seed = TRUE,
                                       future.packages = c("terra", "dplyr"), future.scheduling = 5) %>% bind_rows()
    lccs <- bind_rows(lccs %>% filter(!file %in% c(gone, redo)), lc2)
    step_done("mosaicking")
  }

  lss <- full_join(lss %>% select(-ends_with("proportion")), lccs, by = "file")

  # Mostly cloudy or empty images are deleted and recorded, so they are not downloaded again
  rejected <- lss %>% filter(!is.na(clear_proportion), clear_proportion < (if (is.null(min_clear)) 0.1 else min_clear))
  if (nrow(rejected) > 0) {
    unlink(file.path(area_landsat_dir, rejected$file))
    rej_file <- file.path(area_landsat_dir, "lss_rejected.csv")
    write_csv(rejected %>% select(file, date, satid, fill_proportion, cloud_proportion, clear_proportion) %>%
                mutate(across(everything(), as.character)),
              rej_file, append = file.exists(rej_file))
  }
  lss <- lss %>% filter(!file %in% rejected$file)

  # --- 9. FINAL SCENE TABLE: earlier scenes + the new ones ---
  final <- bind_rows(prev_final, lss %>% mutate(across(everything(), as.character))) %>%
    distinct(file, .keep_all = TRUE)
  final <- readr::type_convert(final, col_types = readr::cols()) %>% arrange(date)
  write_csv(final, final_file)
  message(nrow(lss), " new scene(s) added; ", nrow(final), " scenes in ", final_file)

  attr(final, "failed") <- failed
  return(final)
}

# Internal Function: scene metadata from the image file names
# (<satid>_<correction>_<pathrow>_<date>_<processing date>_<collection>_<tier>_<time>GMT.tif)
parse_landsat_files <- function(lss, site_name) {
  lss$area <- site_name
  lss_parts <- str_split(lss$file, "_")
  lss$collection <- gsub("0", "C", sapply(lss_parts, `[`, 6))
  lss$tier <- sapply(lss_parts, `[`, 7)
  lss$satid <- sapply(lss_parts, `[`, 1)
  lss$path <- as.numeric(substr(sapply(lss_parts, `[`, 3), 1, 3))
  lss$row <- as.numeric(substr(sapply(lss_parts, `[`, 3), 4, 6))
  lss$date <- ymd(sapply(lss_parts, `[`, 4))
  lss$time <- gsub(".tif", "", sapply(lss_parts, `[`, 8))
  lss %>% arrange(date)
}

# Internal Function to Create a Base URL
make_vsicurl_url <- function(base_url) {
  paste0(
    "/vsicurl",
    "?pc_url_signing=yes",
    "&pc_collection=landsat-c2-l2",
    "&url=",
    base_url
  )
}

# Internal Function to Extract Landsat Imagery from STAC.
# Returns list(meta = metadata of the downloaded scenes, log = outcome per scene).
extract_landsat_stac <- function(aoi, epsg, excl_groups, site_name, excl_scenes = character(0),
                                 done_scenes = character(0),
                                 sats = c("LT04", "LT05", "LE07", "LC08", "LC09"),
                                 start_date, end_date, months = 1:12,
                                 minclouds = NULL, min_clear = 0.05, area_landsat_dir, workers,
                                 max_retries = 5, retry_rounds = 2, retry_wait = 60,
                                 http_retries = 10, http_retry_delay = 5, screen_res = 120,
                                 screen_workers = NULL) {

  # Mapping satellites
  sat_map <- c("LT04"="landsat-4", "LT05"="landsat-5", "LE07"="landsat-7", "LC08"="landsat-8", "LC09"="landsat-9")
  sats2 <- sat_map[sats]
  short <- setNames(names(sat_map), sat_map)

  # Search (all pages, retried if the API is busy)
  t_search <- Sys.time()
  it_obj <- stac_search_all("landsat-c2-l2", aoi, start_date, end_date)
  message(sprintf("Catalogue search: %d item(s) in %.1f min", length(it_obj$features),
                  as.numeric(difftime(Sys.time(), t_search, units = "mins"))))

  # scene group of a catalogue item, in the same form as group_from_file()
  feat_group <- function(x) {
    paste(short[[x$properties$platform]],
          sprintf("%03d", as.integer(x$properties$`landsat:wrs_path`)),
          gsub("-", "", substr(x$properties$datetime, 1, 10)), sep = "_")
  }

  # scene (one WRS row of an acquisition): <sat>_<pathrow>_<date>, as landsat_scene_of_file()
  feat_scene <- function(x) {
    paste(short[[x$properties$platform]],
          paste0(sprintf("%03d", as.integer(x$properties$`landsat:wrs_path`)),
                 sprintf("%03d", as.integer(x$properties$`landsat:wrs_row`))),
          gsub("-", "", substr(x$properties$datetime, 1, 10)), sep = "_")
  }

  # Optional catalogue cloud filter (`minclouds`), judged per acquisition (satellite, path, date): all
  # WRS rows of an overpass are kept when one of them passes. By default (NULL) there is none: the
  # AOI itself is checked from the QA band before the download (see screen_acquisitions()).
  it_obj <- it_obj %>% items_filter(filter_fn = function(x) { x$properties$platform %in% sats2 })
  cc_ok <- if (!length(it_obj$features)) character(0) else if (is.null(minclouds)) {
    vapply(it_obj$features, function(x) as.character(x$id), character(1))
  } else {
    vapply(it_obj$features, function(x) as.character(x$id), character(1))[
      cloud_pass_acq(it_obj$features, feat_group, minclouds)]
  }
  it_obj <- it_obj %>%
    items_filter(filter_fn = function(x) { as.character(x$id) %in% cc_ok }) %>%
    items_filter(filter_fn = function(x) { x$properties$platform %in% sats2 }) %>%
    assets_select(asset_names = c("coastal", "blue", "green", "red", "nir08", "swir16", "swir22", "lwir", "lwir11", "qa_pixel", "qa_radsat")) %>%
    items_filter(filter_fn = function(x) { month(ymd_hms(x$properties$datetime)) %in% months }) %>%
    items_filter(filter_fn = function(x) { !feat_group(x) %in% excl_groups }) %>%
    items_filter(filter_fn = function(x) { !feat_scene(x) %in% c(excl_scenes, done_scenes) })

  if (length(it_obj$features) == 0) {
    print("No new Landsat scenes to download!")
    return(list(meta = NULL, log = NULL))
  }

  # --- CLEAR-SKY SCREEN OF THE AOI FROM THE QA BAND ONLY ---
  # Every WRS row of every acquisition: its QA_PIXEL band is read for the AOI only. The rows needed to
  # cover the AOI are chosen from their data, and acquisitions with less than `min_clear` of the AOI
  # clear are not downloaded (they are recorded as rejected, so they are not checked again).
  # Acquisitions with a partial image on disk are completed whatever the sky (they passed before).
  screen <- NULL; screened_need <- NULL; screened_acq <- character(0); rejected_screen <- NULL
  not_needed <- character(0)
  if (!is.null(min_clear)) {
    grid <- landsat_grid(it_obj, aoi, epsg)
    acq_items <- vapply(it_obj$features, feat_group, character(1))
    qa_url <- function(x) make_vsicurl_url(x$assets$qa_pixel$href)
    # catalogue overlap of each row with the AOI: the row covering most is read first
    s2_old <- sf::sf_use_s2()
    prio <- tryCatch(suppressMessages(suppressWarnings({
      sf::sf_use_s2(FALSE)
      fp <- sf::st_make_valid(items_as_sf(it_obj))
      a <- sf::st_geometry(sf::st_transform(aoi, sf::st_crs(fp)))
      vapply(seq_len(nrow(fp)), function(i) {
        g <- sf::st_intersection(sf::st_geometry(fp)[i], a)
        if (length(g)) sum(as.numeric(sf::st_area(g))) else 0
      }, numeric(1))
    })), error = function(e) NULL, finally = suppressMessages(sf::sf_use_s2(s2_old)))
    if (!is.null(prio) && length(prio) != length(it_obj$features)) prio <- NULL
    screen <- screen_acquisitions(it_obj$features, acq_items, qa_url, qa_class_landsat, grid$exte, grid$reso,
                                  sf::st_crs(aoi)$wkt, label = "WRS row", prio = prio, coarse = screen_res,
                                  fill_value = 1, check_bits = TRUE,
                                  workers = screen_pool_size(screen_workers, workers),
                                  log_file = file.path(area_landsat_dir, "lss_screen_log.csv"))
    open_acq <- unique(vapply(strsplit(excl_scenes, "_"), function(z) paste(z[1], substr(z[2], 1, 3), z[3], sep = "_"),
                              character(1)))
    screen$keep <- !screen$ok | screen$acq %in% open_acq | screen$clear >= min_clear
    screened_acq <- screen$acq[screen$ok]
    screened_need <- attr(screen, "need")
    rej <- screen[!screen$keep, ]
    message(sum(!screen$ok), " acquisition(s) could not be checked (downloaded as before); ", nrow(rej),
            " of ", sum(screen$ok), " checked have less than ", 100 * min_clear, " % of the AOI clear and are skipped")
    if (nrow(rej)) {
      rf <- it_obj$features[acq_items %in% rej$acq]
      ra <- acq_items[acq_items %in% rej$acq]
      rejected_screen <- dplyr::tibble(file = vapply(rf, landsat_item_file, character(1)),
                                       date = as.character(as_date(ymd_hms(vapply(rf, function(x) x$properties$datetime, character(1))))),
                                       satid = vapply(rf, function(x) short[[x$properties$platform]], character(1)),
                                       fill_proportion = as.character(round(rej$fill[match(ra, rej$acq)], 4)),
                                       cloud_proportion = as.character(round(rej$cloud[match(ra, rej$acq)], 4)),
                                       clear_proportion = as.character(round(rej$clear[match(ra, rej$acq)], 4)))
    }
    # rows of checked acquisitions that add (almost) nothing to the AOI: recorded, not tried again
    all_ids <- vapply(it_obj$features, function(x) as.character(x$id), character(1))
    nn <- acq_items %in% screened_acq & acq_items %in% screen$acq[screen$keep] & !all_ids %in% screened_need
    if (any(nn)) not_needed <- vapply(it_obj$features[nn], landsat_item_file, character(1))
    keep_ids <- vapply(it_obj$features, function(x) as.character(x$id), character(1))[acq_items %in% screen$acq[screen$keep]]
    it_obj <- it_obj %>% items_filter(filter_fn = function(x) as.character(x$id) %in% keep_ids)
    if (length(it_obj$features) == 0) {
      print("No new Landsat scenes with clear sky over the AOI to download!")
      return(list(meta = NULL, log = NULL, rejected = rejected_screen, not_needed = not_needed))
    }
  }

  suppressMessages({
    suppressWarnings({
      itst <- items_as_sf(it_obj) %>% st_make_valid()
      itst <- st_crop(itst, aoi %>% st_transform(st_crs(itst)))
    })
  })

  if (nrow(itst) == 0) {
    print("No new Landsat scenes to download!")
    return(list(meta = NULL, log = NULL, rejected = rejected_screen, not_needed = not_needed))
  }

  itst$area <- as.numeric(st_area(itst)) / (1000 * 1000)

  # Duplicate handling
  tt <- itst %>%
    mutate(date = as_date(ymd_hms(datetime))) %>%
    group_by(date, instruments, `landsat:wrs_path`, .add = TRUE) %>%
    mutate(n = n()) %>%
    arrange(desc(n)) %>% mutate(gid = cur_group_id()) %>% group_split()

  suppressMessages({
    suppressWarnings({
      sf::sf_use_s2(FALSE) # GEOMETRY FIX
      tt <- lapply(tt, function(x) {
        if (nrow(x) > 1) {
          if (length(unique(x$area)) == 1) {
            x <- x %>% slice(1)
          } else if (nrow(x) > 2) {
            # More than two scenes: keep all, they are merged later in
            # the same-date mosaicking step
            x <- x
          } else {
            stint <- st_intersection(x) %>% st_make_valid() %>% slice(2) %>% st_area %>% as.numeric()
            x <- x %>% filter(area > stint / (1000 * 1000) + 1)
          }
        }
        return(x)
      }) %>% bind_rows()
      sf::sf_use_s2(TRUE)
    })
  })

  # Rows dropped as covered by another row of the same acquisition. The footprints of the catalogue
  # are not reliable for this (above all for Landsat 5: at Kilpisjarvi, 50 of 113 acquisitions of path
  # 195 kept only row 11, which left a median 67 % of the AOI empty): after the download, the dropped rows of
  # every acquisition whose images leave part of the AOI empty are downloaded too and mosaicked.
  # For acquisitions screened from their QA band the rows needed are known from the data, and the
  # footprint rule above is not used for them.
  itst_all <- itst
  it_all <- it_obj
  item_ids <- vapply(it_obj$features, function(x) as.character(x$id), character(1))
  item_scene <- vapply(it_obj$features, function(x) x$properties$`landsat:scene_id`, character(1))
  item_acq <- vapply(it_obj$features, feat_group, character(1))
  keep_scene <- union(item_scene[item_acq %in% screened_acq & item_ids %in% screened_need],
                      intersect(tt %>% pull(`landsat:scene_id`), item_scene[!item_acq %in% screened_acq]))
  # (rows of screened acquisitions left out add less than 0.1 % of the AOI by their data: not retried)
  dropped_ids <- setdiff(item_scene[!item_acq %in% screened_acq], keep_scene)

  itst <- itst %>%
    filter(`landsat:scene_id` %in% keep_scene)

  it_obj <- it_obj %>%
    items_filter(filter_fn = function(x) { x$properties$`landsat:scene_id` %in% keep_scene })

  # all remaining items can be dropped by the duplicate handling (e.g. a re-run in which the only
  # unknown items are partial duplicates of downloaded scenes)
  if (length(it_obj$features) == 0) {
    print("No new Landsat scenes to download!")
    return(list(meta = NULL, log = NULL, rejected = rejected_screen, not_needed = not_needed))
  }
  message(length(it_obj$features), " Landsat scene(s) to download")

  # --- DOWNLOAD IN PARALLEL (FUTURE), WITH RETRIES ---
  res <- process_features_in_parallel(it_obj, area_landsat_dir, aoi, workers, epsg = epsg,
                                      max_retries = max_retries, retry_rounds = retry_rounds,
                                      retry_wait = retry_wait, http_retries = http_retries,
                                      http_retry_delay = http_retry_delay)

  # Second pass: the rows dropped above, for acquisitions whose downloaded images leave part of the AOI
  # empty (fill proportion >= 0.005, as in closed_acquisitions())
  if (length(dropped_ids)) {
    ok <- res$file[res$status %in% c("SUCCESS", "EXISTS")]
    fill <- vapply(ok, function(f) {
      r <- try(terra::rast(file.path(area_landsat_dir, f))[[4]], silent = TRUE)
      if (inherits(r, "try-error")) return(NA_real_)
      mean(is.na(terra::values(r, mat = FALSE)))
    }, numeric(1))
    part_acq <- unique(group_from_file(ok[!is.na(fill) & fill >= 0.005], "landsat"))
    it2 <- it_all %>%
      items_filter(filter_fn = function(x) {
        x$properties$`landsat:scene_id` %in% dropped_ids && feat_group(x) %in% part_acq
      })
    if (length(it2$features)) {
      message(length(it2$features), " more WRS row(s) for ", length(part_acq),
              " acquisition(s) whose images leave part of the area empty")
      res2 <- process_features_in_parallel(it2, area_landsat_dir, aoi, workers, epsg = epsg,
                                           max_retries = max_retries, retry_rounds = retry_rounds,
                                           retry_wait = retry_wait, http_retries = http_retries,
                                           http_retry_delay = http_retry_delay)
      res <- dplyr::bind_rows(res, res2)
    }
  }
  itst <- itst_all

  # Renaming platforms for compatibility
  itst$platform <- unname(short[itst$platform])

  ok_files <- res$file[res$status %in% c("SUCCESS", "EXISTS")]
  idsALL <- itst %>%
    mutate(date = gsub("-", "", as_date(ymd_hms(datetime)))) %>%
    mutate(date2 = gsub("-", "", as_date(ymd_hms(created)))) %>%
    mutate(time = paste0(gsub(":", "", substr(datetime, 12, 19)), "GMT.tif")) %>%
    mutate(file = paste0(platform, "_", `landsat:correction`, "_",
                         `landsat:wrs_path`, `landsat:wrs_row`, "_",
                         date, "_", date2, "_",
                         `landsat:collection_number`, "_", `landsat:collection_category`, "_",
                         time)) %>%
    select(file, date, `eo:cloud_cover`, `view:sun_elevation`) %>%
    rename(DATE_ACQUIRED = date,
           CLOUD_COVER = `eo:cloud_cover`,
           SUN_ELEVATION = `view:sun_elevation`) %>%
    st_drop_geometry() %>%
    filter(file %in% ok_files) %>%
    mutate(DATE_ACQUIRED = ymd(DATE_ACQUIRED)) %>%
    rownames_to_column("id")

  return(list(meta = idsALL, log = res, rejected = rejected_screen, not_needed = not_needed))
}

#' Internal Function: Parallel Feature Processing with Grid Alignment
process_features_in_parallel <- function(it_obj, area_landsat_dir, aoi, workers, epsg,
                                         max_retries = 5, retry_rounds = 2, retry_wait = 60,
                                         http_retries = 10, http_retry_delay = 5) {

  # 1. Grid template (see landsat_grid())
  Sys.setenv(GDAL_HTTP_MAX_RETRY = http_retries, GDAL_HTTP_RETRY_DELAY = http_retry_delay)
  cloud_gdal_env()
  grid <- landsat_grid(it_obj, aoi, epsg)

  # 2. Parallel downloads with retry rounds (workers: the plan set in extract_landsat)
  download_rounds(it_obj$features, process_feature,
                  list(area_landsat_dir = area_landsat_dir, aoi = aoi, exte = grid$exte, reso = grid$reso,
                       max_retries = max_retries, http_retries = http_retries,
                       http_retry_delay = http_retry_delay),
                  retry_rounds = retry_rounds, retry_wait = retry_wait)
}

# Internal: the AOI's grid. The extent comes from the AOI itself, and only the pixel alignment (origin)
# is taken from a scene in the target UTM zone. (Earlier the extent was the AOI cropped to one scene,
# so if that scene covered only part of the AOI, e.g. a neighbouring WRS row, every image got the
# truncated extent.) Returns list(exte = c(xmin, xmax, ymin, ymax), reso).
landsat_grid <- function(it_obj, aoi, epsg) {
  reso_val <- 30
  grid_origin <- c(15, 15) # Landsat C2 UTM grid: pixel corners at 15 m offsets
  idx <- which(vapply(it_obj$features, item_epsg, numeric(1)) == epsg)
  if (length(idx) > 0) {
    tmp_url <- make_vsicurl_url(rstac::assets_url(it_obj$features[[idx[1]]])[[1]])
    r_scene <- try(terra::rast(tmp_url), silent = TRUE)
    if (!inherits(r_scene, "try-error")) {
      grid_origin <- terra::origin(r_scene)
      reso_val <- terra::res(r_scene)[1]
    }
  }
  list(exte = aoi_grid_extent(aoi, epsg, reso_val, grid_origin), reso = reso_val)
}

# Internal: image file name of a Landsat catalogue item, exactly as process_feature() writes it
landsat_item_file <- function(ft) {
  paste0(paste(str_split(ft$id, "_")[[1]][1:4], collapse = "_"), "_",
         gsub("-", "", substr(ft$properties$created, 1, 10)), "_",
         paste(str_split(ft$id, "_")[[1]][5:6], collapse = "_"), "_",
         gsub(":", "", substr(ft$properties$datetime, 12, 19)), "GMT.tif")
}

item_epsg <- function(x) {
  p <- x$properties
  if (!is.null(p$`proj:epsg`)) return(as.numeric(p$`proj:epsg`))
  if (!is.null(p$`proj:code`)) return(as.numeric(sub("^EPSG:", "", p$`proj:code`)))
  NA_real_
}

# Internal Function: AOI bounding box in the target CRS, snapped outwards to
# the satellite pixel grid. Returns c(xmin, xmax, ymin, ymax).
aoi_grid_extent <- function(aoi, epsg, reso, origin) {
  bb <- as.numeric(sf::st_bbox(sf::st_transform(aoi, crs = epsg)))
  snap_down <- function(v, o) floor((v - o) / reso) * reso + o
  snap_up <- function(v, o) ceiling((v - o) / reso) * reso + o
  c(snap_down(bb[1], origin[1]), snap_up(bb[3], origin[1]),
    snap_down(bb[2], origin[2]), snap_up(bb[4], origin[2]))
}


#' Internal Function: Single Feature Extraction with Retry Logic
#'
#' All bands must be read: a band that cannot be opened fails the attempt (earlier
#' versions replaced it with an empty band, which made the image unusable for
#' classification). The image is written under a temporary name and renamed only
#' after it has been read back, so an interrupted run never leaves a partial image
#' that would count as downloaded. Returns a one-row tibble
#' (file, status = SUCCESS / EXISTS / ERROR / BROKEN, attempts, message). `offset`: see locate_landsat().
#' @noRd
process_feature <- function(ft, area_landsat_dir, aoi, exte, reso,
                            max_retries = 5, http_retries = 10, http_retry_delay = 5, offset = c(0, 0)) {

  # self-contained for parallel workers
  make_vsicurl_url <- function(base_url) {
    paste0("/vsicurl", "?pc_url_signing=yes", "&pc_collection=landsat-c2-l2", "&url=", base_url)
  }
  # GDAL retries throttled / failed HTTP requests itself before an attempt fails
  Sys.setenv(GDAL_HTTP_MAX_RETRY = http_retries, GDAL_HTTP_RETRY_DELAY = http_retry_delay)
  cloud_gdal_env()

  nm <- paste0(paste(str_split(ft$id, "_")[[1]][1:4], collapse = "_"), "_",
               gsub("-", "", substr(ft$properties$created, 1, 10)), "_",
               paste(str_split(ft$id, "_")[[1]][5:6], collapse = "_"), "_",
               gsub(":", "", substr(ft$properties$datetime, 12, 19)), "GMT.tif")
  out <- function(status, attempts, msg = "") {
    dplyr::tibble(file = nm, status = status, attempts = as.integer(attempts), message = substr(msg, 1, 500))
  }

  output_file <- file.path(area_landsat_dir, nm)
  if (file.exists(output_file)) return(out("EXISTS", 0))
  tmp_file <- paste0(output_file, ".part")

  full_url <- make_vsicurl_url(rstac::assets_url(ft))
  err <- ""
  prev_bad <- NULL; same_bad <- 0

  for (iii in seq_len(max_retries)) {
    # Open every band separately. A band that fails to open while all the others open is
    # probably a damaged file on the server (rare on the Planetary Computer); when the same
    # band(s) fail in 3 attempts in a row, the scene is given up as BROKEN instead of being
    # retried for minutes. Throttling makes all or varying bands fail, which is retried.
    r_list <- lapply(full_url, function(u) try(terra::rast(u), silent = TRUE))
    bad <- which(vapply(r_list, inherits, logical(1), "try-error"))
    if (length(bad)) {
      err <- paste0("cannot open ", paste(sub(".*/", "", full_url[bad]), collapse = ", "), ": ",
                    trimws(as.character(r_list[[bad[1]]])))
      same_bad <- if (identical(bad, prev_bad)) same_bad + 1 else 1
      prev_bad <- bad
      if (length(bad) < length(full_url) && same_bad >= 3) return(out("BROKEN", iii, err))
      if (iii < max_retries) Sys.sleep(min(300, 5 * 2^(iii - 1)) * stats::runif(1, 0.75, 1.25))
      next
    }
    prev_bad <- NULL; same_bad <- 0
    e <- try({
      r_remote <- terra::rast(r_list)       # all Landsat bands share the 30 m grid

      # Alignment Step: Use Numeric Template to force exact Grid
      # `offset` (map units, x east, y north): a scene whose content is displaced is read where the content
      # of the area lies, and then given the area's own grid (see locate_landsat())
      template <- terra::rast(extent = terra::ext(exte + rep(offset, each = 2)), resolution = reso, crs = sf::st_crs(aoi)$wkt)

      # Cut the scene with the template's extent plus 2 pixels, snapped outward. (Cutting with the
      # AOI let crop() snap to the nearest pixel edge, which dropped the template's outermost row or
      # column wherever the AOI edge lay more than half a pixel inside it; those pixels stayed empty.)
      cut_ext <- terra::ext(terra::project(terra::as.polygons(terra::ext(template), crs = terra::crs(template)),
                                       terra::crs(r_remote))) + 2 * reso
      r_cropped <- terra::crop(r_remote, cut_ext, snap = "out")
      r_final <- terra::project(r_cropped, template, method = "near")
      if (any(offset != 0)) terra::ext(r_final) <- terra::ext(exte)

      # Metadata formatting
      names(r_final) <- sapply(str_split(names(r_final), "_"), function(x) paste(x[8:9], collapse = "_"))
      r_final <- r_final[[c(names(r_final)[grepl("SR_", names(r_final))] %>% sort,
                            names(r_final)[grepl("ST_", names(r_final))] %>% sort,
                            names(r_final)[grepl("QA_", names(r_final))] %>% sort)]]
      terra::writeRaster(r_final, tmp_file, filetype = "GTiff", datatype = "INT2U",
                         overwrite = TRUE, NAflag = 0)

      # read the written image back before it counts as downloaded
      chk <- terra::rast(tmp_file)
      if (terra::nlyr(chk) != terra::nlyr(r_final)) stop("written image has missing bands")
      invisible(terra::global(chk[[1]], "notNA"))
      if (!file.rename(tmp_file, output_file)) stop("could not rename ", tmp_file)
    }, silent = TRUE)

    if (!inherits(e, "try-error")) return(out("SUCCESS", iii))
    err <- trimws(as.character(e))
    unlink(tmp_file)
    if (iii < max_retries) Sys.sleep(min(300, 5 * 2^(iii - 1)) * stats::runif(1, 0.75, 1.25))
  }
  out("ERROR", max_retries, err)
}

#' Quality Control: Reset Workers
#' Call this function after your loop rounds are completely finished.
#' @export
snowman_cleanup <- function() {
  if (!inherits(future::plan(), "sequential")) {
    future::plan(future::sequential)
    message("Parallel workers shut down and session reset to sequential.")
  }
}

# Internal Function to check if raster files work properly
check_raster <- function(image, image_dir){
  fpath <- file.path(image_dir, image)
  
  # 1. Attempt to open header
  r <- try(terra::rast(fpath), silent = TRUE)
  if(inherits(r, "try-error")) return(image)
  
  # 2. Force a read of the min/max values 
  # This verifies that the actual data blocks/tiles are readable
  chk <- try(terra::minmax(r), silent = TRUE)
  
  if(inherits(chk, "try-error")) {
    return(image)
  } else {
    return(NULL)
  }
}

# Internal: fill, cloud and clear proportions of an image (QA_PIXEL bits 8-9: high-confidence cloud;
# fill: no data in band 4, the images being written with NAflag = 0). NA proportions: the image cannot
# be read (also the readability check of the new images).
calc_coverages <- function(image, image_dir) {
  tryCatch({
    rs <- terra::rast(file.path(image_dir, image))
    qa_name <- names(rs)[grepl("_pixel", names(rs), ignore.case = TRUE)]
    if (length(qa_name) == 0) stop("QA band not found")
    v <- terra::values(rs[[c(4, match(qa_name[1], names(rs)))]], mat = TRUE)
    n <- nrow(v)
    fill <- sum(is.na(v[, 1])) / n
    q <- as.integer(v[, 2])
    cloud <- sum(!is.na(q) & bitwAnd(q, 768L) == 768L) / n
    dplyr::tibble(file = image, fill_proportion = fill, cloud_proportion = cloud, clear_proportion = 1 - (fill + cloud))
  }, error = function(e) dplyr::tibble(file = image, fill_proportion = NA_real_, cloud_proportion = NA_real_,
                                       clear_proportion = NA_real_))
}

# Internal: mosaic the WRS rows (files) of one acquisition into the first file; the others are deleted.
# TRUE, or the error message.
mosaic_rows <- function(files, image_dir) {
  out <- tryCatch({
    out_file <- file.path(image_dir, files[1])
    tmp_file <- paste0(out_file, ".part")
    mosaic_landsat(file.path(image_dir, files), tmp_file)
    if (!file.rename(tmp_file, out_file)) stop("could not replace ", out_file)
    unlink(file.path(image_dir, files[-1]))
    TRUE
  }, error = function(e) conditionMessage(e))
  out
}

# Internal: one image from the WRS rows (files on the same grid) of an acquisition. Reflectances and
# temperatures are averaged where the rows overlap; the QA layers are bit fields, whose averages are
# meaningless (the average of "clear", 21824, and of the fill value, 1, reads as snow and water), so they
# are taken from the first row that has data in the pixel. The fill value 1 of QA_PIXEL is a valid number
# for terra, so it is set to NA before the mosaicking and written back where no row has data.
mosaic_landsat <- function(files, filename) {
  rs <- lapply(files, terra::rast)
  nm <- names(rs[[1]])
  is_qa <- grepl("^qa_", nm, ignore.case = TRUE)
  lyr <- vector("list", 0)
  if (any(!is_qa)) {
    lyr$refl <- terra::mosaic(terra::sprc(lapply(rs, function(r) r[[which(!is_qa)]])), fun = "mean")
  }
  for (i in which(is_qa)) {
    px <- grepl("pixel", nm[i], ignore.case = TRUE)
    q <- lapply(rs, function(r) if (px) terra::subst(r[[i]], 1, NA) else r[[i]])
    m <- terra::mosaic(terra::sprc(q), fun = "first")
    lyr[[nm[i]]] <- if (px) terra::subst(m, NA, 1) else m
  }
  out <- terra::rast(unname(lyr))
  out <- out[[order(c(which(!is_qa), which(is_qa)))]]
  names(out) <- nm
  terra::writeRaster(out, filename, overwrite = TRUE, filetype = "GTiff", datatype = "INT2U", NAflag = 0)
  invisible(filename)
}

# Internal: QA_PIXEL values that Landsat Collection 2 never holds: a flag that disagrees with its confidence
# (cloud, cloud shadow, snow, cirrus: the flag is set exactly where the confidence is high), a reserved
# confidence (medium shadow, snow or cirrus), no cloud confidence, or the fill bit together with others.
# They arise when the QA values of two WRS rows are averaged (snowman up to 0.2.0).
qa_pixel_invalid <- function(q) {
  q <- as.integer(q)
  bit <- function(i) bitwAnd(q, bitwShiftL(1L, i)) > 0
  conf <- function(i) bitwAnd(bitwShiftR(q, i), 3L)
  cloud <- conf(8); shadow <- conf(10); snow <- conf(12); cirrus <- conf(14)
  # (the USGS tables list Landsat 8 / 9 "medium-confidence cloud with shadow", 24088, with the cloud flag set)
  flag <- bit(3) & !(cloud == 2L & bit(4))
  bad <- bit(0) | cloud == 0L | shadow %in% c(0L, 2L) | snow %in% c(0L, 2L) | cirrus == 2L |
    flag != (cloud == 3L) | bit(4) != (shadow == 3L) | bit(5) != (snow == 3L) | bit(2) != (cirrus == 3L)
  !is.na(q) & q != 1L & bad
}

# Internal: scene of Landsat image files (one WRS row of an acquisition): <sat>_<pathrow>_<date>
landsat_scene_of_file <- function(files) {
  if (!length(files)) return(character(0))
  vapply(strsplit(basename(files), "_"), function(z) {
    if (length(z) < 4) return(NA_character_)
    paste(z[1], z[3], z[4], sep = "_")
  }, character(1))
}

# Internal: scenes (sat_pathrow_date) downloaded in earlier runs or found not needed by the screening,
# from imagery/download_log.csv
done_landsat_scenes <- function(image_dir) {
  f <- file.path(image_dir, "download_log.csv")
  if (!file.exists(f)) return(character(0))
  lg <- tryCatch(readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c")),
                 error = function(e) NULL)
  if (is.null(lg) || !all(c("file", "status") %in% names(lg))) return(character(0))
  unique(stats::na.omit(landsat_scene_of_file(lg$file[lg$status %in% c("SUCCESS", "EXISTS", "NOT_NEEDED")])))
}
