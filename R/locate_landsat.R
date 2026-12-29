#' Check and Correct the Geolocation of Landsat Scenes
#'
#' Some Landsat scenes are not where their georeference says: mostly Tier 2 scenes of Landsat 4-5 TM and
#' Landsat 7, up to 8 km off in the tests. Their pixels then get the predictors of the wrong place
#' (classification), enter the median images, and give snow and greenness at the wrong place to every later
#' analysis. This function finds the place of every scene that can be displaced, whatever its sensor, and
#' corrects it. kinos and ruska rely on its result. Run it after [extract_landsat()] and
#' [calc_static_predictors()] (it needs their elevation model), before [calc_predictors()] and
#' [classify_landsat()].
#'
#' **How a scene is recognised.** By the fine pattern of the near infrared (each pixel minus the mean of its
#' 3 x 3 neighbourhood, divided by the local spread), which follows ridges, streams and shores. It is compared
#' with the mean pattern of the 10 clearest Tier 1 Landsat 8-9 scenes of the season (24 half-months; Landsat 7 and then
#' Tier 1 TM scenes stand in where these are missing), at every shift of up to a third of the area's width.
#' Snow, haze and thin cloud do not matter as long as the ground shows: every scene is compared with and
#' without the pixels that the QA band calls cloud. TM and Tier 2 Landsat 7 scenes that are not recognised get a second
#' look, with shifts of up to 70 % of the width and the references of the neighbouring half-months.
#'
#' The height of a match is counted in standard deviations above the other shifts around it, so the same limits
#' hold at every site: 5 for a match within 3 pixels of the scene's place, 7 for one farther away, which must
#' also be 1.3 times as high as any other (mirror images, which should match nowhere, reach 6).
#'
#' **What is checked.** All TM scenes, all Tier 2 scenes and the scenes that serve as reference. Of the other
#' Tier 1 scenes of Landsat 7-9 the 40 clearest of each sensor in the snow-free season are measured as well, for the
#' offset of a few metres that a sensor can have (`geo_x`, `geo_y`; ruska corrects its models for it). The rest is not
#' checked: none of 10 865 such scenes in the tests was displaced.
#'
#' **What is done.**
#' * Displaced scenes are downloaded again so that their content lands on its place and fills the area, and
#'   checked once more. Without a connection (or `redownload = FALSE`) their content is moved in the file, which
#'   leaves a strip of the area empty; the next run with a connection downloads them.
#' * Scenes that are clearly (height 12) 0.75 pixels or more off are moved by whole pixels in the file. Smaller
#'   offsets are only recorded: resampling would blur the image.
#' * Tier 2 TM scenes can lack the terrain correction (no ground control points were found for them): high ground
#'   is then displaced away from the satellite's track, by up to 5 pixels per 1000 m. It is put back with the
#'   elevation model and the view angle, where this fits the reference clearly better. A small stretch or turn
#'   of such an image is taken out as well.
#' * Images that show the ground twice (two WRS rows of a pass, one of them displaced, averaged by snowman up to
#'   0.2.1) are downloaded again.
#' * Tier 2 TM and Landsat 7 scenes whose place stays unknown, mostly because of cloud, are moved to
#'   `imagery/geolocation_rejected/` (`set_aside`). `scenes.csv` in that folder lists them, those that show most
#'   ground first, for a look by eye. They are not used by any later step. All other scenes that are
#'   not recognised are kept ("unverified"), and so are all of them where the check does not recognise the clear Tier 1
#'   scenes of the season either (a landscape without a lasting pattern).
#'
#' Images that are changed lose their classification, so that [classify_landsat()] classifies them again.
#'
#' **Repeated runs** check only scenes that are new, or whose download failed. Scenes that were checked or set aside
#' by snowman up to 0.2.1 are checked again once.
#'
#' @param image_df Check only these scenes (a data frame with a column `file`). Default, and with the whole scene
#'   table of the site (as from [extract_landsat()] or [search_image_df()]): all scenes of the site, also those that
#'   were set aside earlier.
#' @param site_name,base_landsat_dir As in [extract_landsat()].
#' @param redownload Download displaced scenes again. With `FALSE` their content is only moved in the file.
#' @param set_aside Move Tier 2 TM and Landsat 7 scenes whose place stays unknown to
#'   `imagery/geolocation_rejected/`. With `FALSE` they are kept as "unverified", and those set aside earlier
#'   are taken back (only the scenes of `image_df`, if given).
#' @param workers Parallel R processes.
#' @param force Check all scenes again.
#' @return The scene table (`lss_final.csv`), invisibly, with the columns
#'   * `geo_status`: "in place", "relocated" (was displaced by more than 3 pixels), "unverified" (its place could not
#'     be found) or "not checked" (Tier 1 scenes of Landsat 7-9);
#'   * `geo_dx`, `geo_dy`: whole pixels (east, south) that its content was away from its place and has been moved back;
#'   * `geo_x`, `geo_y`: the offset that is left (pixels east and south);
#'   * `geo_z`: height of the match;
#'   * `geo_terrain`: `TRUE` where a missing terrain correction was added (`NA`: cannot be told, or not relevant);
#'   * `geo_parts`: largest offset left in one of nine parts of the image (Tier 2 TM scenes; pixels);
#'   * `geo_version`: version of the check (2).
#'
#'   `geolocation_landsat.csv` in the site's folder has the details of every checked scene.
#' @examples
#' \dontrun{
#' image_df <- locate_landsat(site_name = "Kilpisjarvi", base_landsat_dir = "/data/landsat", workers = 8)
#' table(image_df$geo_status, image_df$tier)
#'
#' # scenes without a place: look at them, and take back the ones that are fine
#' dir <- "/data/landsat/Kilpisjarvi/imagery/geolocation_rejected"
#' aside <- read.csv(file.path(dir, "scenes.csv"))
#' terra::plotRGB(terra::rast(file.path(dir, aside$file[1])), 4, 3, 2, stretch = "lin")
#' locate_landsat(aside[1, ], "Kilpisjarvi", "/data/landsat", set_aside = FALSE)
#' }
#' @export
locate_landsat <- function(image_df = NULL, site_name, base_landsat_dir, redownload = TRUE, set_aside = TRUE,
                           workers = 1, force = FALSE) {
  site_dir <- file.path(base_landsat_dir, site_name)
  img_dir <- file.path(site_dir, "imagery")
  aside_dir <- file.path(img_dir, "geolocation_rejected")
  final_file <- file.path(img_dir, "lss_final.csv")
  if (!file.exists(final_file)) stop("No scene table ", final_file, ": run extract_landsat() first", call. = FALSE)
  dem_file <- dem_path(file.path(site_dir, "predictors"))
  tmp_dir <- file.path(img_dir, "geolocation_tmp")                     # new versions of images, before they replace the old
  unlink(tmp_dir, recursive = TRUE); dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  # --- 1. The scenes: those of the scene table and those set aside earlier ---
  sc <- geo_scene_table(site_name, img_dir, aside_dir)
  sc$on_disk <- file.exists(sc$image)
  if (!any(sc$on_disk)) stop("No images in ", img_dir, call. = FALSE)
  log_file <- file.path(site_dir, "geolocation_landsat.csv")
  log <- geo_read_log(log_file)
  waiting <- sc$file %in% log$file[grepl("download", log$action) & grepl("failed|not downloaded", log$action)]
  named <- if (is.null(image_df)) rep(FALSE, nrow(sc)) else sc$file %in% image_df$file
  # the whole scene table stands for the whole site: the scenes set aside earlier are not in it, but belong to it
  asked <- if (is.null(image_df) || all(named[!sc$aside])) rep(TRUE, nrow(sc)) else named
  known <- sc$geo_version %in% 2 & !force

  # taken back: scenes set aside earlier because their place is unknown (double images only when asked for)
  back <- asked & sc$aside & sc$on_disk & known & !set_aside & (sc$geo_reason %in% "no place found" | named)
  if (any(back)) {
    message(sum(back), " scene(s) taken back from ", aside_dir)
    sc$geo_status[back] <- "unverified"; sc$geo_reason[back] <- NA; sc$aside[back] <- FALSE
  }

  grid <- geo_grid(sc$image[which(sc$on_disk)[1]])
  info <- geo_scene_info(sc$file, grid)
  ref <- geo_pick_references(info, sc$clear_proportion, sc$on_disk & !sc$aside)
  need <- info$tm | info$tier == "T2" | seq_len(nrow(sc)) %in% unlist(ref) |
    geo_sample(info, sc$clear_proportion, sc$on_disk & !sc$aside, grid$lat)
  todo <- which(asked & sc$on_disk & need & (!known | (waiting & redownload)))
  skip <- asked & sc$on_disk & !need & !known
  sc$geo_status[skip] <- "not checked"; sc$geo_dx[skip] <- 0L; sc$geo_dy[skip] <- 0L; sc$geo_version[skip] <- 2L

  res <- NULL
  if (!length(todo)) {
    message("No scenes to check: ", sum(sc$geo_version %in% 2 & !sc$aside), " of ", sum(!sc$aside), " have been checked")
  } else {
    message("Finding the place of ", length(todo), " of ", sum(sc$on_disk), " Landsat scenes (", grid$nr, " x ", grid$nc,
            " pixels; the other Tier 1 scenes of Landsat 7-9 need no check)")
    chk <- geo_checker(sc$image, info, ref, grid, dem_file, workers)
    on.exit(chk$stop(), add = TRUE)
    res <- geo_solve(sc, info, todo, waiting[todo], chk, grid, tmp_dir, redownload, workers)
    bad <- res$status == "unreadable"
    if (any(bad)) message("  ", sum(bad), " image(s) cannot be read, e.g. ", sc$file[res$i[bad][1]], ": left as they are")
    res <- res[!bad, ]
    if (!nrow(res)) res <- NULL
  }

  # --- 2. Decisions for the scenes without a place ---
  changed <- integer(0)
  if (!is.null(res)) {
    i <- res$i
    found <- res$status == "in place"
    sc$geo_status[i] <- ifelse(!found, "unverified", ifelse(res$far, "relocated", "in place"))
    sc$geo_dx[i] <- res$dx; sc$geo_dy[i] <- res$dy
    sc$geo_x[i] <- ifelse(found, round(res$x, 3), NA); sc$geo_y[i] <- ifelse(found, round(res$y, 3), NA)
    sc$geo_z[i] <- round(res$z, 1); sc$geo_terrain[i] <- res$terrain; sc$geo_parts[i] <- res$parts
    sc$geo_version[i] <- 2L
    # scenes that can be displaced and were not recognised are set aside, unless the check does not recognise the
    # clear Tier 1 scenes of the season either
    can_tell <- geo_recognisable(info, sc)[info$bin[i]]
    lost <- !found & info$tier[i] == "T2" & info$old[i] & can_tell & set_aside
    away <- lost | res$double
    sc$aside[i] <- away
    sc$geo_reason[i] <- ifelse(res$double, "shows the ground twice", ifelse(lost, "no place found", NA))
    kept <- !found & info$tier[i] == "T2" & info$old[i] & !can_tell
    if (any(kept)) message("  ", sum(kept), " Tier 2 scene(s) without a place are kept: the check does not recognise the ",
                           "clear Tier 1 scenes of their season either")
    changed <- i[res$image != sc$image[i]]
  }

  # --- 3. The new images replace the old ones; scenes set aside or taken back change their folder ---
  if (any(sc$aside & sc$on_disk)) dir.create(aside_dir, showWarnings = FALSE)
  target <- file.path(ifelse(sc$aside, aside_dir, img_dir), sc$file)
  newest <- sc$image
  if (!is.null(res)) newest[res$i] <- res$image
  move <- which(sc$on_disk & newest != target)
  for (k in move) {
    if (!file.rename(newest[k], target[k])) stop("could not write ", target[k], call. = FALSE)
    if (sc$image[k] != target[k]) unlink(sc$image[k])
  }
  sc$image <- target
  drop_stale_classifications(img_dir, sc$file[union(changed, which(sc$aside))])
  if (length(changed)) {
    cv <- dplyr::bind_rows(lapply(changed, function(k) calc_coverages(sc$file[k], dirname(sc$image[k]))))
    for (v in intersect(c("fill_proportion", "cloud_proportion", "clear_proportion"), names(sc))) sc[[v]][changed] <- cv[[v]]
  }

  # --- 4. The tables ---
  final <- geo_write_tables(sc, img_dir, aside_dir)
  if (!is.null(res)) {
    geo_write_log(log_file, log, res, sc, info)
    st <- sc$geo_status[todo]; out <- sc$aside[todo]
    n <- function(what, x) if (sum(x)) paste(sum(x), what)
    message("  ", paste(c(n("in place", st == "in place" & !out), n("displaced and put in place", st == "relocated" & !out),
                          n("kept unverified", st == "unverified" & !out),
                          n("set aside (imagery/geolocation_rejected)", out)), collapse = ", "))
    done <- c(n("moved by 1 to 3 pixels", grepl("moved by", res$action)),
              n("with the missing terrain correction added", res$terrain %in% TRUE),
              n("downloaded again", grepl("^downloaded", res$action)),
              n("moved in the file (run again with a connection to download them)", grepl("not downloaded|failed", res$action)))
    if (length(done)) message("  ", paste(done, collapse = ", "))
  }
  invisible(final)
}

# Internal: the scene table with the images on disk: lss_final.csv and the scenes that were set aside (with
# `aside` TRUE), completed with the columns of the check; `image`: path of the image
geo_scene_table <- function(site_name, img_dir, aside_dir) {
  lss <- readr::read_csv(file.path(img_dir, "lss_final.csv"), show_col_types = FALSE)
  lss$aside <- rep(FALSE, nrow(lss))
  files <- setdiff(list.files(aside_dir, pattern = "^L[A-Z][0-9]{2}_.*GMT\\.tif$"), lss$file)
  if (length(files)) {
    f <- file.path(aside_dir, "scenes.csv")
    old <- if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) else NULL
    old <- old[old$file %in% files, ]
    new <- setdiff(files, old$file)
    if (length(new)) {                                                 # set aside by snowman up to 0.2.1
      add <- dplyr::full_join(parse_landsat_files(new, site_name),
                              dplyr::bind_rows(lapply(new, calc_coverages, image_dir = aside_dir)), by = "file")
      meta <- file.path(img_dir, "lss.csv")
      if (file.exists(meta)) {
        m <- readr::read_csv(meta, show_col_types = FALSE)
        add <- dplyr::left_join(add, m[, setdiff(intersect(names(m), names(lss)), c(setdiff(names(add), "file")))], by = "file")
      }
      old <- geo_bind(old, add)
    }
    old$aside <- TRUE
    lss <- geo_bind(lss, old)
  }
  for (v in c("geo_status", "geo_reason")) if (!v %in% names(lss)) lss[[v]] <- NA_character_
  for (v in c("geo_dx", "geo_dy", "geo_version")) if (!v %in% names(lss)) lss[[v]] <- NA_integer_
  for (v in c("geo_x", "geo_y", "geo_z", "geo_parts")) if (!v %in% names(lss)) lss[[v]] <- NA_real_
  if (!"geo_terrain" %in% names(lss)) lss$geo_terrain <- NA
  for (v in c("geo_x", "geo_y", "geo_z", "geo_parts", "geo_dx", "geo_dy", "geo_version")) lss[[v]] <- as.numeric(lss[[v]])
  for (v in c("geo_status", "geo_reason")) lss[[v]] <- as.character(lss[[v]])
  lss$geo_terrain <- as.logical(lss$geo_terrain)
  lss$geo_support <- NULL                                              # of the check up to 0.2.1
  if (is.null(lss$clear_proportion)) lss$clear_proportion <- NA_real_
  lss$image <- file.path(ifelse(lss$aside, aside_dir, img_dir), lss$file)
  lss
}

# Internal: rows of two scene tables together; a column that is text in one of them stays text
geo_bind <- function(a, b) {
  if (is.null(a) || !nrow(a)) return(b)
  for (v in intersect(names(a), names(b))) if (!identical(class(a[[v]]), class(b[[v]]))) {
    if (is.character(a[[v]]) || is.character(b[[v]])) { a[[v]] <- as.character(a[[v]]); b[[v]] <- as.character(b[[v]]) }
    else if (is.logical(a[[v]]) && all(is.na(a[[v]]))) a[[v]] <- b[[v]][NA_integer_][rep(1, nrow(a))]
    else if (is.logical(b[[v]]) && all(is.na(b[[v]]))) b[[v]] <- a[[v]][NA_integer_][rep(1, nrow(b))]
  }
  dplyr::bind_rows(a, b)
}

# Internal: writes lss_final.csv, the table of the scenes set aside and their rows in lss_rejected.csv (so that
# extract_landsat() does not download them again); returns the scene table
geo_write_tables <- function(sc, img_dir, aside_dir) {
  own <- c("aside", "image", "on_disk", "geo_reason")
  final <- sc[!sc$aside, setdiff(names(sc), own)]
  readr::write_csv(final, file.path(img_dir, "lss_final.csv"))
  f <- file.path(aside_dir, "scenes.csv")
  a <- sc[sc$aside, setdiff(names(sc), c("aside", "image", "on_disk"))]
  if (nrow(a)) readr::write_csv(a[order(-a$clear_proportion), ], f) else unlink(f)
  rej_file <- file.path(img_dir, "lss_rejected.csv")
  if (nrow(a) || file.exists(rej_file)) {
    rej <- if (file.exists(rej_file)) readr::read_csv(rej_file, show_col_types = FALSE,
                                                      col_types = readr::cols(.default = "c")) else NULL
    if (!is.null(rej)) rej <- rej[!rej$file %in% sc$file, ]            # those of this table: written anew
    if (nrow(a)) {
      add <- as.data.frame(a)[, intersect(c("file", "date", "satid", "fill_proportion", "cloud_proportion",
                                            "clear_proportion"), names(a))]
      add$reason <- "geolocation"
      rej <- dplyr::bind_rows(rej, dplyr::mutate(add, dplyr::across(dplyr::everything(), as.character)))
    }
    readr::write_csv(rej, rej_file)
  }
  final
}

# Internal: the details of every scene checked (one row per scene, the latest check). Files of the check up to
# 0.2.1 have other columns and are replaced.
geo_read_log <- function(file) {
  none <- data.frame(file = character(0), action = character(0))
  if (!file.exists(file)) return(none)
  x <- readr::read_csv(file, show_col_types = FALSE)
  if (all(c("file", "action", "version") %in% names(x))) as.data.frame(x) else none
}
geo_write_log <- function(file, log, res, sc, info) {
  i <- res$i
  x <- data.frame(file = sc$file[i], sensor = info$sat[i], tier = info$tier[i], date = as.character(info$date[i]),
                  status = ifelse(sc$aside[i], paste0("set aside: ", sc$geo_reason[i]), sc$geo_status[i]),
                  height = round(res$z, 1), found_dx = res$found_dx, found_dy = res$found_dy,
                  second_height = round(res$z2, 1), reference = res$reference, with_data = round(res$valid, 3),
                  clear = round(res$clear, 3), action = res$action, terrain_missing = res$terrain,
                  stretch = round(res$stretch, 2), parts = res$parts,
                  time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), version = 2L)
  if (nrow(log)) {
    log$date <- as.character(log$date); log$time <- as.character(log$time)
    x <- dplyr::bind_rows(log[!log$file %in% x$file, ], x)
  }
  readr::write_csv(x, file)
}

# Internal: the area's grid, from one of its images
geo_grid <- function(file) {
  r <- terra::rast(file)
  e <- unname(as.vector(terra::ext(r)))
  cen <- terra::project(terra::vect(matrix(c(mean(e[1:2]), mean(e[3:4])), 1), crs = terra::crs(r)), "EPSG:4326")
  ll <- terra::crds(cen)[1, ]
  list(nr = terra::nrow(r), nc = terra::ncol(r), ext = e, res = terra::res(r)[1], crs = terra::crs(r),
       lon = ll[[1]], lat = ll[[2]])
}

# Internal: what the check needs to know of the scenes, from their file names. bin: half-month of the year
# (1-24); tm: Landsat 4-5; old: sensors whose Tier 2 scenes can be displaced (TM and Landsat 7); group: sensors
# whose offsets of a few metres are measured separately (Landsat 7 from 2020, when it drifted to earlier
# overpasses, and evening passes of Landsat 8-9 at high latitudes, have their own)
geo_scene_info <- function(files, grid) {
  p <- strsplit(basename(files), "_")
  g <- function(i) vapply(p, function(z) if (length(z) >= i) z[i] else NA_character_, "")
  sat <- substr(basename(files), 1, 4); date <- as.Date(g(4), "%Y%m%d")
  t <- sub("GMT.*$", "", g(8))
  hour <- (as.numeric(substr(t, 1, 2)) + as.numeric(substr(t, 3, 4)) / 60 + grid$lon / 15) %% 24
  tm <- sat %in% c("LT04", "LT05"); tier <- g(7)
  oli <- !tm & sat != "LE07"
  noon <- if (any(oli & tier == "T1")) stats::median(hour[oli & tier == "T1"]) else stats::median(hour)
  off <- abs((hour - noon + 12) %% 24 - 12) > 3
  data.frame(sat = sat, tier = tier, date = date, wrs_path = as.integer(substr(g(3), 1, 3)),
             bin = as.integer(pmin((as.integer(format(date, "%j")) - 1) %/% 15.25, 23) + 1), tm = tm,
             old = tm | sat == "LE07",
             group = paste0(ifelse(tm, "TM", ifelse(oli, "OLI", ifelse(date >= as.Date("2020-01-01"), "ETM+ late", "ETM+"))),
                            ifelse(off, " evening", "")))
}
geo_bin_distance <- function(a, b) { d <- abs(a - b); pmin(d, 24 - d) }

# Internal: the reference scenes of the 24 half-months: the 10 clearest Tier 1 scenes of Landsat 8-9 of the half-month
# and its neighbours (up to 2 on each side, until there are 6), so that all sensors are measured against the same one.
# Where these are missing, those of Landsat 7-9 (up to 4 half-months away, at least 3), then Tier 1 TM scenes.
geo_pick_references <- function(info, clear, usable, n = 10L) {
  clear[is.na(clear)] <- 0
  t1 <- usable & info$tier %in% "T1" & clear > 0.05
  pick <- function(b, ok, far, least) {
    for (h in seq_len(far)) {
      j <- which(ok & geo_bin_distance(info$bin, b) <= h)
      if (length(j) >= least) return(j[order(-clear[j])][seq_len(min(n, length(j)))])
    }
    integer(0)
  }
  lapply(1:24, function(b) {
    j <- pick(b, t1 & info$group == "OLI", 2, 6)
    if (!length(j)) j <- pick(b, t1 & !info$tm, 4, 3)
    if (!length(j)) j <- pick(b, t1, 4, 3)
    j
  })
}

# Internal: the `n` clearest Tier 1 scenes of each later sensor in the snow-free season (18 June to 17 September; half a
# year later on the southern hemisphere, all year in the tropics), for the offset of a few metres that a sensor
# can have (TRUE/FALSE per scene). Under snow the pattern is mostly the shading of the terrain, which moves with the sun.
geo_sample <- function(info, clear, usable, lat, n = 40L) {
  clear[is.na(clear)] <- 0
  season <- if (abs(lat) < 23.5) 1:24 else if (lat > 0) 12:17 else c(24, 1:5)
  out <- rep(FALSE, nrow(info))
  ok <- usable & info$tier %in% "T1" & !info$tm & info$bin %in% season & clear > 0.1
  for (g in unique(info$group[ok])) {
    j <- which(ok & info$group == g)
    out[j[order(-clear[j])][seq_len(min(n, length(j)))]] <- TRUE
  }
  out
}

# Internal: does the check recognise the Tier 1 scenes of a season? TRUE per half-month where at least 80 % of
# the checked Tier 1 scenes with over 30 % clear ground within two half-months (at least 3) are in place
geo_recognisable <- function(info, sc) {
  ctrl <- info$tier %in% "T1" & sc$clear_proportion >= 0.3 & sc$geo_version %in% 2 &
    sc$geo_status %in% c("in place", "relocated", "unverified")
  seen <- sc$geo_status %in% c("in place", "relocated")
  vapply(1:24, function(b) {
    j <- which(ctrl & geo_bin_distance(info$bin, b) <= 2)
    length(j) >= 3 && mean(seen[j]) >= 0.8
  }, NA)
}

# Internal: the check as a function of images: builds the references (kept in a temporary folder), and returns
# list(check, rewrite, stop). check(i, images): the results (a data frame, one row each) of the scenes i (rows of
# `info`), read from `images`. rewrite(): see geo_rewrite(), in parallel.
geo_checker <- function(images, info, ref, grid, dem_file, workers) {
  cl <- geo_cluster(workers)
  run <- function(x, f, ...) {
    environment(f) <- if (is.null(cl)) environment(geo_checker) else globalenv()
    if (is.null(cl)) lapply(x, f, ...) else parallel::clusterApplyLB(cl, x, f, ...)
  }
  ref_dir <- tempfile("geo_ref"); dir.create(ref_dir)
  t0 <- Sys.time()
  use <- sort(unique(unlist(ref))); use <- use[order(info$date[use] - as.Date(format(info$date[use], "%Y-01-01")))]
  jobs <- lapply(split(use, (seq_along(use) - 1) %/% 8), function(j)
    list(images = images[j], bins = lapply(j, function(k) which(vapply(ref, function(v) k %in% v, NA)))))
  sums <- run(unname(jobs), geo_sum_patterns)
  bins <- which(lengths(ref) > 0)
  for (b in bins) {
    q <- Filter(Negate(is.null), lapply(sums, function(s) s[[as.character(b)]]))
    saveRDS(list(s = Reduce(`+`, lapply(q, `[[`, "s")), n = Reduce(`+`, lapply(q, `[[`, "n"))),
            file.path(ref_dir, paste0(b, ".rds")), compress = FALSE)
  }
  rm(sums)
  message(sprintf("  references from %d scenes: %.1f min", length(use), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  ref_images <- images
  check <- function(i, images) {
    s <- data.frame(id = seq_along(i), image = images, far = info$old[i] & (info$tm[i] | info$tier[i] == "T2"),
                    fit = info$tm[i] & info$tier[i] == "T2", wrs_path = info$wrs_path[i], bin = info$bin[i])
    # the half-months in whose reference a scene is (left out when it is checked), and its image there
    s$own <- lapply(i, function(k) which(vapply(ref, function(v) k %in% v, NA))); s$in_ref <- ref_images[i]
    jobs <- unlist(lapply(split(seq_along(i), s$bin), function(v) split(v, (seq_along(v) - 1) %/% 12)), recursive = FALSE)
    r <- run(unname(lapply(jobs, function(v) s[v, ])), geo_check_group, ref_dir = ref_dir, bins = bins, dem_file = dem_file,
             lon = grid$lon, lat = grid$lat, res = grid$res)
    r <- do.call(rbind, r)
    r[order(r$id), setdiff(names(r), "id")]
  }
  rewrite <- function(jobs) invisible(run(jobs, geo_rewrite_job, dem_file = dem_file))
  list(check = check, rewrite = rewrite,
       stop = function() { unlink(ref_dir, recursive = TRUE); if (!is.null(cl)) parallel::stopCluster(cl); cl <<- NULL })
}

# Internal: parallel R processes that have the functions of the check (NULL for one worker). Each runs its maths
# libraries with one thread and may use all cores of the job (on some clusters processes inherit the single core
# that the session's first thread was bound to).
geo_cluster <- function(workers) {
  workers <- cpu_workers(workers, "the geolocation check")
  if (workers <= 1) return(NULL)
  cl <- parallelly::makeClusterPSOCK(workers, rscript_envs = c(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                                                               MKL_NUM_THREADS = "1", OMP_PROC_BIND = "false"))
  ns <- environment(geo_cluster)
  helpers <- new.env(parent = globalenv())
  nm <- grep("^geo_|^relief_shift$|^wrs_track_lon$|^write_landsat_image$", ls(ns), value = TRUE)
  for (f in nm) { x <- get(f, envir = ns); if (is.function(x)) { environment(x) <- globalenv(); assign(f, x, envir = helpers) } }
  parallel::clusterExport(cl, ls(helpers), envir = helpers)
  parallel::clusterCall(cl, function(cpus) {
    requireNamespace("terra", quietly = TRUE)
    if (length(cpus) && .Platform$OS.type == "unix") try(parallel::mcaffinity(cpus), silent = TRUE)
    NULL
  }, cpus = job_cpus())
  cl
}

# Internal: sums and counts of the patterns of some reference scenes per half-month (runs on workers)
geo_sum_patterns <- function(job) {
  acc <- list()
  for (k in seq_along(job$images)) {
    S <- tryCatch(geo_read(job$images[k]), error = function(e) NULL)
    if (is.null(S) || !any(S$ok)) next
    w <- S$ok & !S$cloud
    t <- geo_texture(S$x, S$ok) * w
    for (b in as.character(job$bins[[k]])) {
      if (is.null(acc[[b]])) acc[[b]] <- list(s = 0, n = 0)
      acc[[b]]$s <- acc[[b]]$s + t; acc[[b]]$n <- acc[[b]]$n + w
    }
  }
  acc
}

# Internal: the scenes `job` (rows: images of one half-month) against the references (runs on workers). One row
# per scene: status ("in place", "displaced", "no place", "unreadable"), the best match (height z, whole-pixel shift dx, dy and
# sub-pixel shift x, y; z_near: the highest within 3 pixels), the second one, and for Tier 2 TM scenes in place
# the results of geo_fine_fit()
geo_check_group <- function(job, ref_dir, bins, dem_file, lon, lat, res) {
  d <- abs(bins - job$bin[1]); d <- pmin(d, 24 - d)
  near <- bins[order(d, abs(bins - job$bin[1]))]; near <- near[sort(d) <= 3]
  keep <- new.env()
  sums <- function(b) {                                                # read when needed, once per group
    k <- paste0("s", b)
    if (is.null(keep[[k]])) keep[[k]] <- readRDS(file.path(ref_dir, paste0(b, ".rds")))
    keep[[k]]
  }
  pattern <- function(b, S, own) {                                     # mean of at least 2 scenes, without the scene itself
    q <- sums(b)
    if (own) { O <- if (is.null(S$old)) S else S$old; w <- O$ok & !O$cloud; q$s <- q$s - O$tex * w; q$n <- q$n - w }
    m <- q$s / pmax(q$n, 1); m[q$n < 2] <- 0; m
  }
  frame <- function(nr, nc, share) geo_frame(nr, nc, max(4, floor(min(nr, nc) * share)))
  pattern_fft <- function(b, S, own, fr, look) {
    if (own) return(geo_fft(pattern(b, S, TRUE), fr))
    k <- paste0("f", look, "_", b)
    if (is.null(keep[[k]])) keep[[k]] <- geo_fft(pattern(b, S, FALSE), fr)
    keep[[k]]
  }
  fit_names <- c("terrain", "relief_x", "relief_y", "elev0", "ax", "bx", "cx", "ay", "by", "cy", "n_parts", "parts",
                 "r_shift", "r_terrain", "r_linear", "r_both")
  one <- function(j) {
    out <- c(list(id = job$id[j], status = "no place", ref = NA_character_, z = NA_real_, dx = NA_real_, dy = NA_real_,
                  x = NA_real_, y = NA_real_, z2 = NA_real_, dx2 = NA_real_, dy2 = NA_real_, z_near = NA_real_,
                  valid = NA_real_, clear = NA_real_), stats::setNames(as.list(rep(NA_real_, length(fit_names))), fit_names))
    S <- tryCatch(geo_read(job$image[j]), error = function(e) NULL)
    if (is.null(S)) { out$status <- "unreadable"; return(out) }
    out$valid <- mean(S$ok); out$clear <- mean(S$ok & !S$cloud)
    if (sum(S$ok) < 1500 || !length(near)) return(out)
    S$tex <- geo_texture(S$x, S$ok)
    if (length(job$own[[j]]) && job$in_ref[j] != job$image[j]) {        # (the reference holds its earlier image)
      S$old <- geo_read(job$in_ref[j]); S$old$tex <- geo_texture(S$old$x, S$old$ok)
    }
    own <- function(b) b %in% job$own[[j]]
    nr <- nrow(S$x); nc <- ncol(S$x); at <- near[1]
    put <- function(p, b, look) {
      if (!length(p)) return(invisible())
      q <- geo_best(p); st <- geo_status(q)
      if (st == "no place" && !is.na(out$z) && q$z <= out$z) return(invisible())
      out$status <<- st; at <<- b
      out$ref <<- paste0(if (b == near[1]) "season" else "near season",
                         if (length(p) > 1 && identical(q, p$all)) ", with cloud pixels" else "")
      for (v in c("z", "dx", "dy", "x", "y", "z2", "dx2", "dy2", "z_near")) out[[v]] <<- q[[v]]
    }
    fr <- frame(nr, nc, 1 / 3)
    put(geo_match(pattern_fft(near[1], S, own(near[1]), fr, 1), geo_scene_fft(S, fr), fr), near[1], 1)
    if (out$status == "no place" && job$far[j]) {
      fr <- frame(nr, nc, 0.7); Fs <- geo_scene_fft(S, fr)
      for (b in near) {
        put(geo_match(pattern_fft(b, S, own(b), fr, 2), Fs, fr), b, 2)
        if (out$status != "no place") break
      }
    }
    if (job$fit[j] && out$status == "in place" && out$z_near >= 12) {
      if (is.null(keep$h)) keep$h <- geo_elevation(dem_file, job$image[j])
      R <- pattern(at, S, own(at)); k <- paste0("parts", at)
      if (!own(at) && is.null(keep[[k]])) keep[[k]] <- geo_part_frames(R, keep$h)
      G <- if (own(at)) geo_part_frames(R, keep$h) else keep[[k]]
      f <- geo_fine_fit(R, G, S, keep$h, relief_shift(job$wrs_path[j], lon, lat, res), out$dx, out$dy, out$x, out$y)
      for (v in fit_names) if (!is.null(f[[v]])) out[[v]] <- as.numeric(f[[v]])
    }
    out
  }
  r <- lapply(seq_len(nrow(job)), one)
  as.data.frame(stats::setNames(lapply(names(r[[1]]), function(v) unlist(lapply(r, `[[`, v))), names(r[[1]])))
}

# Internal: elevation (matrix) on the grid of an image
geo_elevation <- function(dem_file, image) {
  r <- terra::rast(image); d <- terra::rast(dem_file)[[1]]
  if (!terra::compareGeom(d, r, stopOnError = FALSE)) d <- terra::resample(d, r, method = "bilinear")
  h <- matrix(terra::values(d, mat = FALSE), terra::nrow(r), terra::ncol(r), byrow = TRUE)
  if (anyNA(h)) h[is.na(h)] <- if (all(is.na(h))) 0 else stats::median(h, na.rm = TRUE)
  h
}

# Internal: one correction of an image (runs on workers). job: file, out, and dx, dy (whole pixels) or fit (a row
# of the results of the check)
geo_rewrite_job <- function(job, dem_file) {
  tryCatch({
    if (is.null(job$fit)) geo_rewrite(job$file, job$out, job$dx, job$dy) else {
      f <- geo_field(job$fit, geo_elevation(dem_file, job$file))
      geo_rewrite(job$file, job$out, f$dx, f$dy)
    }
    TRUE
  }, error = function(e) conditionMessage(e))
}

# Internal: finds the place of the scenes `todo` and makes corrected images in tmp_dir. After every correction the
# new image is checked again, and it is taken only when it is in place. Returns a data frame with a row per
# scene: i (row of sc), image (path of its newest version), status, dx, dy (whole pixels moved so far, in all
# runs), x, y (what is left), found_dx, found_dy (the offset found now), and what was done (action)
geo_solve <- function(sc, info, todo, waiting, chk, grid, tmp_dir, redownload, workers) {
  n <- length(todo); t0 <- Sys.time()
  zero <- function(x) ifelse(is.na(x), 0, x)
  img <- sc$image[todo]; dx <- zero(sc$geo_dx[todo]); dy <- zero(sc$geo_dy[todo])
  R <- chk$check(todo, img)
  message(sprintf("  checked in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  first <- R
  action <- character(n)
  two <- function(R) (R$status != "unreadable" & R$z >= 8 & R$z2 >= 8) %in% TRUE   # a second match as clear as a first one
  double <- two(R)
  again <- double | (waiting & redownload)                             # to be downloaded at the present offset
  one_row <- rep(FALSE, n)                                             # with one WRS row only
  fetched <- rep(FALSE, n); fixed <- rep(FALSE, n); tries <- integer(n)
  is_t2_tm <- info$tm[todo] & info$tier[todo] == "T2"
  terrain <- rep(NA, n); parts <- rep(NA_real_, n); stretch <- rep(NA_real_, n)
  add <- function(i, what) action[i] <<- ifelse(action[i] == "", what, paste(action[i], what, sep = "; "))
  version <- 0L; new_name <- function(i) { version <<- version + 1L; file.path(tmp_dir, paste0(version, "_", sc$file[todo[i]])) }
  rewrite <- function(jobs, i) {                                       # TRUE where the corrected image was written
    r <- chk$rewrite(jobs); made <- vapply(r, isTRUE, NA)
    if (any(!made)) message("    ", sum(!made), " image(s) could not be corrected, e.g. ", sc$file[todo[i[!made][1]]], ": ",
                            r[!made][[1]])
    made
  }

  # --- displaced scenes and double images: download again (or move the content in the file) ---
  if (redownload && any(again | R$status == "displaced") && !archive_reachable()) {
    message("  the image archive cannot be reached: displaced scenes are moved in their files, and downloaded by the next run")
    redownload <- FALSE
  }
  for (round in 1:4) {
    go <- which((again | (R$status == "displaced" & !double)) & tries < round)
    if (!length(go)) break
    tries[go] <- round
    ndx <- dx[go] + ifelse(again[go], 0, R$dx[go]); ndy <- dy[go] + ifelse(again[go], 0, R$dy[go])
    out <- vapply(go, new_name, ""); ok <- rep(FALSE, length(go))
    if (redownload) {
      message("  downloading ", length(go), " scene(s) again", if (round == 1) " at their place")
      got <- fetch_scenes(sc$file[todo[go]], ndx, ndy, out, grid, workers, one_row[go])
      ok <- vapply(got, isTRUE, NA)
      add(go[ok], ifelse(one_row[go[ok]], "downloaded again: one row", "downloaded again")); fetched[go[ok]] <- TRUE
      if (any(!ok)) {
        why <- vapply(got[!ok], function(e) substr(as.character(e)[1], 1, 200), "")
        message("    ", sum(!ok), " download(s) failed, e.g. ", sc$file[todo[go[!ok][1]]], ": ", why[1])
      }
      if (isTRUE(attr(got, "no_archive"))) {
        message("  the image archive does not answer: the other displaced scenes are moved in their files, and downloaded by the next run")
        redownload <- FALSE
      }
    }
    mv <- which(!ok & !again[go])                                      # (a double image cannot be repaired in its file)
    if (length(mv)) {
      jobs <- lapply(mv, function(k) list(file = img[go[k]], out = out[k], dx = R$dx[go[k]], dy = R$dy[go[k]]))
      made <- rewrite(jobs, go[mv])
      ok[mv] <- made
      add(go[mv[made]], if (redownload) "moved in the file, download failed" else "moved in the file, not downloaded")
    }
    stuck <- go[!ok]                                                   # neither: stays as it is
    if (length(stuck)) {
      add(stuck, if (redownload) "download failed" else "not downloaded"); tries[stuck] <- 9L; again[stuck] <- FALSE
    }
    go2 <- go[ok]; out <- out[ok]; ndx <- ndx[ok]; ndy <- ndy[ok]
    if (!length(go2)) next
    N <- chk$check(todo[go2], out)
    twice <- two(N)
    for (k in seq_along(go2)) {
      i <- go2[k]
      if (double[i] && twice[k]) {                                     # still double: a row that could not be aligned
        if (one_row[i]) { again[i] <- FALSE; tries[i] <- 9L; add(i, "still double") } else one_row[i] <- TRUE
      } else if (double[i] || N$status[k] %in% c("in place", "displaced")) {
        img[i] <- out[k]; dx[i] <- ndx[k]; dy[i] <- ndy[k]; R[i, ] <- N[k, ]; double[i] <- again[i] <- FALSE
      } else if (again[i]) {                                           # the image that is there stays
        again[i] <- FALSE; add(i, "download failed: another image")
      } else {                                                         # not confirmed at its supposed place
        R$status[i] <- "no place"; add(i, "place not confirmed")
      }
    }
  }
  R$status[R$status == "displaced"] <- "no place"

  # --- scenes in place: small shifts, missing terrain correction, stretch ---
  field <- is_t2_tm & R$status == "in place" & !double & !is.na(R$ax) & (R$terrain %in% 1 | R$bx != 0 | R$cx != 0)
  small <- R$status == "in place" & !double & !field & R$z_near >= 12 & pmax(abs(R$x), abs(R$y)) >= 0.75
  go <- which(field %in% TRUE | small %in% TRUE)
  if (length(go)) {
    out <- vapply(go, new_name, "")
    sx <- round(ifelse(field[go] %in% TRUE, R$ax[go], R$x[go])); sy <- round(ifelse(field[go] %in% TRUE, R$ay[go], R$y[go]))
    jobs <- lapply(seq_along(go), function(k) c(list(file = img[go[k]], out = out[k]),
      if (field[go[k]] %in% TRUE) list(fit = as.list(R[go[k], ])) else list(dx = sx[k], dy = sy[k])))
    made <- rewrite(jobs, go)
    N <- chk$check(todo[go], out)
    for (k in which(made)) {
      i <- go[k]
      if (N$status[k] != "in place" || N$z_near[k] < 0.9 * R$z_near[i]) next
      if (field[i] %in% TRUE) {
        c2 <- grid$nc / 2000; r2 <- grid$nr / 2000                     # from the middle to the corners
        stretch[i] <- max(sqrt((R$bx[i] * c2 + R$cx[i] * r2)^2 + (R$by[i] * c2 + R$cy[i] * r2)^2),
                          sqrt((R$bx[i] * c2 - R$cx[i] * r2)^2 + (R$by[i] * c2 - R$cy[i] * r2)^2))
        terrain[i] <- R$terrain[i] == 1; parts[i] <- R$parts[i]
        if (terrain[i] %in% TRUE) add(i, "terrain correction added")
        if (isTRUE(stretch[i] > 0)) add(i, "stretch taken out")
      }
      if (sx[k] != 0 || sy[k] != 0) add(i, sprintf("moved by %d, %d pixels", sx[k], sy[k]))
      img[i] <- out[k]; dx[i] <- dx[i] + sx[k]; dy[i] <- dy[i] + sy[k]
      keep <- R[i, c("ax", "terrain", "parts")]
      R[i, ] <- N[k, ]; R[i, c("ax", "terrain", "parts")] <- keep; fixed[i] <- TRUE
    }
  }
  rest <- is_t2_tm & R$status == "in place" & !fixed & !is.na(R$ax)
  rest <- which(rest %in% TRUE)
  terrain[rest] <- ifelse(is.na(R$terrain[rest]), NA, FALSE); parts[rest] <- R$parts[rest]
  # a scene that an earlier run corrected keeps this information
  terrain[sc$geo_terrain[todo] %in% TRUE & !fetched & R$status == "in place"] <- TRUE
  data.frame(i = todo, image = img, status = R$status, far = pmax(abs(dx), abs(dy)) > 3, double = double,
             dx = dx, dy = dy, x = R$x, y = R$y, z = ifelse(R$status == "in place", R$z_near, R$z), z2 = first$z2,
             reference = R$ref, valid = R$valid, clear = R$clear,
             found_dx = ifelse(first$status == "displaced", first$dx, round(first$x)),
             found_dy = ifelse(first$status == "displaced", first$dy, round(first$y)),
             terrain = terrain, parts = parts, stretch = stretch, action = action)
}

# --------------------------------------------------------------------------
# Downloading a scene at its place
# --------------------------------------------------------------------------

# Internal: fetch_scene() for several scenes, in parallel, with the retries of download_rounds(). TRUE or the error message for
# each; attribute "no_archive": the archive was busy or out of reach for too long.
fetch_scenes <- function(files, dx, dy, out, grid, workers = 1, one_row = rep(FALSE, length(files))) {
  restore <- use_workers(max(1L, min(as.integer(workers), length(files))), network = TRUE)
  on.exit(restore(), add = TRUE)
  jobs <- lapply(seq_along(files), function(k) list(file = files[k], dx = dx[k], dy = dy[k], out = out[k], one_row = one_row[k]))
  x <- download_rounds(jobs, fetch_one, list(grid = grid), image_dir = dirname(out[1]), file_fun = function(j) basename(j$file),
                       href_fun = function(j) stac_url(), max_failed = 1)          # (a step goes on without the scenes that fail)
  res <- lapply(seq_along(files), function(k) if (x$status[k] == "SUCCESS") TRUE else x$message[k])
  attr(res, "no_archive") <- any(x$status == "NETWORK") && !any(x$status == "SUCCESS")
  res
}

# Internal: one job of fetch_scenes(), as download_rounds() wants it
fetch_one <- function(job, grid) {
  x <- tryCatch(suppressMessages(fetch_scene(job$file, job$dx, job$dy, job$out, grid, job$one_row)), error = function(e) e)
  dplyr::tibble(file = basename(job$file), attempts = 1L,
                status = if (isTRUE(x)) "SUCCESS" else if (inherits(x, "snowman_download")) x$status else "ERROR",
                message = if (isTRUE(x)) "" else substr(conditionMessage(x), 1, 500))
}

# Internal: downloads a scene (all WRS rows of its pass that the area needs) so that the content that lies dx
# columns east and dy rows south of its place is written on the area's grid, as one image `out`. Tier 1 rows are
# in place and are read there. Rows that are displaced against each other are aligned (join_rows()), and
# downloaded again at their own offset when they lie more than 3 pixels apart, so that they fill the area.
# one_row: only the first row that shows the area.
fetch_scene <- function(file, dx, dy, out, grid, one_row = FALSE) {
  p <- strsplit(basename(file), "_")[[1]]
  sat_map <- c(LT04 = "landsat-4", LT05 = "landsat-5", LE07 = "landsat-7", LC08 = "landsat-8", LC09 = "landsat-9")
  day <- as.Date(p[4], "%Y%m%d")
  box <- function(o) {
    e <- grid$ext + c(o[1], o[1], o[2], o[2])
    sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = e[1], ymin = e[3], xmax = e[2], ymax = e[4]), crs = sf::st_crs(grid$crs))))
  }
  offset <- c(dx * grid$res, -dy * grid$res)                           # map units: east, north
  around <- box(c(0, 0))
  if (any(offset != 0))
    around <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(sf::st_geometry(around), sf::st_geometry(box(offset))))))
  it <- stac_search_all("landsat-c2-l2", around, day, day, new_watch(first = 10, max_wait = 1))   # (long waits: download_rounds())
  it <- suppressWarnings(rstac::items_filter(it, filter_fn = function(x) {              # (warns where nothing is left)
    x$properties$platform == sat_map[[p[1]]] &&
      sprintf("%03d", as.integer(x$properties$`landsat:wrs_path`)) == substr(p[3], 1, 3)
  }))
  if (!length(it$features)) stop_download("BROKEN", "the pass was not found in the catalogue")
  it <- rstac::assets_select(it, asset_names = c("coastal", "blue", "green", "red", "nir08", "swir16", "swir22",
                                                 "lwir", "lwir11", "qa_pixel", "qa_radsat"))
  row <- vapply(it$features, function(x) sprintf("%03d", as.integer(x$properties$`landsat:wrs_row`)), "")
  t1 <- vapply(it$features, function(x) identical(x$properties$`landsat:collection_category`, "T1"), NA)
  tmp <- tempfile("fetch", dirname(out)); dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  get <- function(k, o, name) {
    d <- file.path(tmp, name); dir.create(d, showWarnings = FALSE)
    x <- process_feature(it$features[[k]], area_landsat_dir = d, aoi = box(c(0, 0)), exte = grid$ext, reso = grid$res,
                         offset = o)
    if (x$status == "NO_OVERLAP") return(NULL)
    if (!x$status %in% c("SUCCESS", "EXISTS")) stop_download(x$status, x$message)
    f <- file.path(d, x$file)
    if (all(is.na(terra::values(terra::rast(f)[[4]], mat = FALSE)))) NULL else f
  }
  # Tier 1 rows first (the scene's own before the others), then the scene's own row, then the others, until the
  # area is covered. The offset is that of the scene's own row and of Tier 2 rows.
  own <- row == substr(p[3], 4, 6)
  at <- function(k) if (t1[k] && !own[k]) c(0, 0) else offset
  got <- NULL
  for (k in order(!t1, !own)) {
    f <- get(k, at(k), paste0("row", row[k]))
    if (is.null(f)) next
    if (!is.null(got)) {
      s <- row_shift(got[1], f)
      if (max(abs(s)) > 3) {
        g <- get(k, at(k) + c(s[1], -s[2]) * grid$res, paste0("row", row[k], "b"))
        if (!is.null(g)) f <- g
      }
    }
    got <- c(got, f)
    if (one_row) break
    if (mean(rowSums(vapply(got, function(g) !is.na(terra::values(terra::rast(g)[[4]], mat = FALSE)), logical(grid$nr * grid$nc)))
             > 0) >= 0.999) break
  }
  if (!length(got)) stop_download("BROKEN", "no data in the area")
  join_rows(got, out)
  chk <- terra::rast(out)
  if (terra::nrow(chk) != grid$nr || terra::ncol(chk) != grid$nc || !isTRUE(all.equal(unname(as.vector(terra::ext(chk))), grid$ext)))
    stop("the new image is not on the area's grid")
  TRUE
}
