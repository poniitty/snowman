#' Check and Correct the Geolocation of Landsat TM Scenes
#'
#' Some Landsat 4-5 TM scenes, mostly Tier 2, are not where their georeference says: in the tests up to
#' 2.2 km off, and some show another place entirely. Their pixels then get the predictors of the wrong
#' place (classification), enter the median images, and give snow at the wrong place to every later
#' analysis. This function checks every TM scene against references whose geolocation is reliable and
#' that do not depend on the TM scenes, finds displaced scenes over a wide search, and downloads them
#' again so that their content lands on its true place and fills the area. Run it after
#' [extract_landsat()] and [calc_static_predictors()], before [calc_predictors()] and
#' [classify_landsat()]. Finer errors (a few pixels, in any sensor) are left to the packages that use
#' the classifications (kinos, ruska).
#'
#' **References** (each used where it carries information):
#' * terrain shading: the cosine of the solar incidence angle on the DEM at the scene's sun position
#'   (from its acquisition time), against the scene's brightness (green band where the clear part is
#'   mostly snow, near infrared otherwise), both high-pass filtered. Strong under snow and at low sun;
#'   absent in flat terrain;
#' * water: ESA WorldCover water (`ESAW.tif`) against the scene's darkness in the near infrared on clear,
#'   snow-free pixels (lake shores, also in flat terrain; not when the lakes are frozen and snow-covered);
#' * fingerprints: NDSI, NDVI and near infrared of the scene against the mean of up to `max_refs`
#'   Tier 1 scenes of the other sensors (ETM+, OLI) within `ref_days` of the same day of the year,
#'   weighted by how consistent that reference is between odd and even years.
#' All images and references are high-pass filtered (minus their 9 x 9 pixel mean), so that the
#' correlations follow edges and shapes rather than broad gradients.
#'
#' **Search.** For every reference, the masked normalised cross-correlation for every shift up to
#' `max_shift_frac` of the area's width in each direction (one third: at least 44 % of the area still
#' overlaps) is computed at once with FFTs at full resolution, so no coarse-to-fine steps are needed.
#' Each correlation surface is standardised by its robust spread (median, MAD), and the surfaces of the
#' informative references are summed.
#'
#' **Decisions.** A reference's own peak counts when its standardised height reaches `z_min`; another
#' reference agrees when its peak lies within 2 pixels and reaches `z_agree`. A peak is confirmed by one
#' counting and one agreeing reference, or by one reference reaching `z_strong`, and not at the edge of
#' the search.
#' * in place: the combined peak is within `local_px` of zero and reaches `z_min`;
#' * relocated: a confirmed peak farther away, and the offsets found separately in the four quadrants of
#'   the area agree within one pixel (a pure shift, no rotation or distortion). The scene is downloaded
#'   again at the offset (`redownload`);
#' * no match: a confirmed offset whose quadrants disagree, or a scene without a confirmed peak anywhere
#'   although it is clear in at least `min_clear` of the area and the references recognise an in-place
#'   scene of that season: a control scene (the clearest of the five reference scenes nearest in day of
#'   the year, left out of the fingerprint reference) reaches `z_control` near zero. Such a scene shows
#'   another place, is garbled, or is covered by cloud or haze that its QA band missed (in the tests
#'   both happened); it is of no use either way. Tier 2 scenes without a match are dropped from everything that follows: their images are moved to
#'   `imagery/geolocation_rejected/` and they are recorded in `lss_rejected.csv`, so they are not
#'   downloaded again. Tier 1 scenes without a match are kept and flagged;
#' * unverified: none of these (cloudy; flat, snow-covered and lake-poor; references that do not
#'   recognise the season): kept.
#'
#' The result is added to `lss_final.csv` (`geo_status`; `geo_dx`, `geo_dy`: for relocated scenes, the
#' pixels east and south of its place that the content was found; `geo_z`, `geo_support`) and written in full to
#' `geolocation_landsat.csv`. Scenes with a status are not checked again unless `force`.
#'
#' @param image_df The scene table of [extract_landsat()] (default: `lss_final.csv` of the site).
#' @param site_name,base_landsat_dir As in [extract_landsat()].
#' @param sensors Sensors whose scenes are checked (file name prefixes).
#' @param max_shift_frac Largest shift searched, as a fraction of the area's width.
#' @param local_px Offsets up to this many pixels count as in place.
#' @param z_min,z_agree,z_strong,z_control Standardised peak heights (see Decisions): the height above the
#'   median of the correlation surface in units of 1.5 robust standard deviations.
#' @param min_clear Smallest clear share (QA band) of a scene without a match (see Decisions).
#' @param ref_days,max_refs Fingerprint references (see References).
#' @param redownload Download relocated scenes again at their offset. With `FALSE` the offsets are only
#'   recorded.
#' @param workers Parallel R processes.
#' @param force Check scenes again that have a status.
#' @param group_days,group_size Scenes are checked in groups of up to `group_size` scenes within the same
#'   `group_days` days of the year, which share their references and control (read and prepared once
#'   per group; the references are the ones nearest to the group's middle day).
#' @return The scene table with the geolocation columns, invisibly.
#' @export
locate_landsat <- function(image_df = NULL, site_name, base_landsat_dir, sensors = c("LT04", "LT05"),
                           max_shift_frac = 1 / 3, local_px = 3, z_min = 8, z_agree = 5, z_strong = 20,
                           z_control = 12, min_clear = 0.4, ref_days = 20, max_refs = 30, redownload = TRUE,
                           workers = 1, force = FALSE, group_days = 5, group_size = 8) {
  site_dir <- file.path(base_landsat_dir, site_name)
  img_dir <- file.path(site_dir, "imagery"); pred_dir <- file.path(site_dir, "predictors")
  final_file <- file.path(img_dir, "lss_final.csv")
  lss <- readr::read_csv(final_file, show_col_types = FALSE)
  if (!is.null(image_df)) lss <- lss[lss$file %in% image_df$file, ]
  lss <- lss[file.exists(file.path(img_dir, lss$file)), ]
  if (!"geo_status" %in% names(lss)) lss$geo_status <- NA_character_
  if (!all(file.exists(file.path(pred_dir, "ESAW.tif")))) {
    stop("No static predictors in ", pred_dir, ": run calc_static_predictors() first", call. = FALSE)
  }
  dem_file <- dem_path(pred_dir)
  sat <- substr(lss$file, 1, 4)
  tier <- ifelse(grepl("_T2_", lss$file), "T2", "T1")
  doy <- as.integer(format(as.Date(lss$date), "%j")); year <- as.integer(format(as.Date(lss$date), "%Y"))
  cand <- which(sat %in% sensors & (force | is.na(lss$geo_status)))
  if (!length(cand)) {
    message("No scenes to check (sensors ", paste(sensors, collapse = ", "), ")")
    return(invisible(lss))
  }
  refs_ok <- which(!sat %in% sensors & tier == "T1")
  tmpl <- terra::rast(file.path(img_dir, lss$file[1]))
  nr <- terra::nrow(tmpl); nc <- terra::ncol(tmpl)
  max_lag <- floor(min(nr, nc) * max_shift_frac)
  cen <- terra::project(terra::vect(matrix(c(mean(as.vector(terra::ext(tmpl))[1:2]), mean(as.vector(terra::ext(tmpl))[3:4])), 1),
                                    crs = terra::crs(tmpl)), "EPSG:4326")
  ll <- terra::crds(cen)[1, ]
  sp <- landsat_sun(lss$file, ll[[1]], ll[[2]])
  # Scenes are checked in groups of up to `group_size` scenes of the same `group_days` days of the year,
  # which share their references: the reference scenes (nearest in day of the year to the group's
  # middle day) are read, the fingerprint and its FFTs made and the control tested once per group.
  bin <- (doy[cand] - 1) %/% group_days
  grp <- split(cand, bin)
  grp <- unlist(lapply(grp, function(g) split(g, ceiling(seq_along(g) / group_size))), recursive = FALSE)
  jobs <- lapply(grp, function(ks) {
    mid <- round(mean(doy[ks]))
    d <- abs(((doy[refs_ok] - mid + 182) %% 365) - 182)
    w <- refs_ok[d <= ref_days]
    w <- w[order(d[d <= ref_days])][seq_len(min(max_refs, length(w)))]
    # control: the clearest of the five references nearest in day of the year
    cl <- if ("clear_proportion" %in% names(lss)) lss$clear_proportion[w] else rep(1, length(w))
    ctrl <- if (length(w)) which.max(replace(cl, seq_along(cl) > 5, -Inf)) else NA_integer_
    list(files = file.path(img_dir, lss$file[ks]), sun_elev = sp$elev[ks], sun_az = sp$az[ks],
         refs = file.path(img_dir, lss$file[w]), ref_odd = year[w] %% 2 == 1, control = ctrl,
         ctrl_elev = if (length(w)) sp$elev[w[ctrl]] else NA, ctrl_az = if (length(w)) sp$az[w[ctrl]] else NA)
  })
  message("Checking the geolocation of ", length(cand), " scene(s) (", paste(sensors, collapse = ", "),
          ") in ", length(jobs), " group(s): shifts up to ", max_lag, " px (",
          round(max_lag * terra::res(tmpl)[1] / 1000, 1), " km)")
  t0 <- Sys.time()
  res <- run_workers(jobs, locate_group, workers, dem_file = dem_file, esaw_file = file.path(pred_dir, "ESAW.tif"),
                     max_lag = max_lag, local_px = local_px, z_min = z_min, z_agree = z_agree, z_strong = z_strong,
                     z_control = z_control, min_clear = min_clear)
  message(sprintf("  searched in %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res <- unlist(lapply(res, function(x) split(x, seq_len(nrow(x)))), recursive = FALSE)
  cand <- unlist(grp)
  tab <- do.call(rbind, lapply(seq_along(res), function(i) data.frame(file = lss$file[cand[i]], tier = tier[cand[i]], res[[i]])))
  tab$status[tab$status == "no match" & tab$tier == "T1"] <- "no match, Tier 1 kept"

  # relocate: download again at the offset (content dx columns east and dy rows south of its place)
  if (redownload && any(tab$status == "relocated")) {
    for (i in which(tab$status == "relocated")) {
      ok <- try(relocate_scene(tab$file[i], tab$dx[i], tab$dy[i], img_dir, tmpl), silent = TRUE)
      if (inherits(ok, "try-error")) {
        tab$status[i] <- "relocation failed"
        message("  could not download ", tab$file[i], " again: ", trimws(as.character(ok)))
      }
    }
  }
  # drop Tier 2 scenes without a match from everything that follows (the images are moved, not deleted)
  drop <- tab$file[tab$status %in% c("no match", "relocation failed") & tab$tier == "T2"]
  if (length(drop)) {
    rej_dir <- file.path(img_dir, "geolocation_rejected"); dir.create(rej_dir, showWarnings = FALSE)
    file.rename(file.path(img_dir, drop), file.path(rej_dir, drop))
    drop_stale_classifications(img_dir, drop)
    rej <- lss[lss$file %in% drop, intersect(c("file", "date", "satid", "fill_proportion", "cloud_proportion",
                                               "clear_proportion"), names(lss))]
    rej$reason <- "geolocation"
    rej_file <- file.path(img_dir, "lss_rejected.csv")
    readr::write_csv(dplyr::mutate(rej, dplyr::across(dplyr::everything(), as.character)), rej_file,
                     append = file.exists(rej_file))
  }
  # record
  log_file <- file.path(site_dir, "geolocation_landsat.csv")
  tab$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  readr::write_csv(tab, log_file, append = file.exists(log_file))
  full <- readr::read_csv(final_file, show_col_types = FALSE)
  for (v in c("geo_status", "geo_dx", "geo_dy", "geo_z", "geo_support")) if (!v %in% names(full)) full[[v]] <- NA
  m <- match(tab$file, full$file)
  moved <- tab$status == "relocated"
  full$geo_status[m] <- tab$status
  full$geo_dx[m] <- ifelse(moved, tab$dx, 0L); full$geo_dy[m] <- ifelse(moved, tab$dy, 0L)
  if (any(moved) && redownload) {
    cv <- dplyr::bind_rows(lapply(tab$file[moved], calc_coverages, image_dir = img_dir))
    for (v in intersect(c("fill_proportion", "cloud_proportion", "clear_proportion"), names(full)))
      full[[v]][match(cv$file, full$file)] <- cv[[v]]
  }
  full$geo_z[m] <- round(tab$z, 1); full$geo_support[m] <- tab$support
  full <- full[!full$file %in% drop, ]
  readr::write_csv(full, final_file)
  st <- table(factor(tab$status, c("in place", "relocated", "unverified", "no match", "no match, Tier 1 kept", "relocation failed")))
  message(paste(sprintf("%s %d", names(st), as.integer(st)), collapse = ", "),
          if (length(drop)) paste0("; ", length(drop), " Tier 2 scene(s) dropped") else "")
  invisible(full)
}

# Internal: sun elevation and azimuth (degrees) at the acquisition time of Landsat files
landsat_sun <- function(files, lon, lat) {
  p <- strsplit(basename(files), "_")
  t <- as.POSIXct(vapply(p, function(z) paste(z[4], sub("GMT.tif$", "", z[8])), ""), format = "%Y%m%d %H%M%S", tz = "UTC")
  sun_position(t, lon, lat)
}

# Internal: sun elevation and azimuth (degrees, clockwise from north) at times t (POSIXct) and a place (NOAA
# solar equations, without refraction)
sun_position <- function(t, lon, lat) {
  rad <- pi / 180
  jd <- as.numeric(t) / 86400 + 2440587.5; T <- (jd - 2451545) / 36525
  L0 <- (280.46646 + T * (36000.76983 + T * 0.0003032)) %% 360
  M <- 357.52911 + T * (35999.05029 - 0.0001537 * T); e <- 0.016708634 - T * (0.000042037 + 0.0000001267 * T)
  C <- sin(M * rad) * (1.914602 - T * (0.004817 + 0.000014 * T)) + sin(2 * M * rad) * (0.019993 - 0.000101 * T) +
    sin(3 * M * rad) * 0.000289
  lam <- L0 + C - 0.00569 - 0.00478 * sin((125.04 - 1934.136 * T) * rad)
  eps <- 23 + (26 + (21.448 - T * (46.815 + T * (0.00059 - T * 0.001813))) / 60) / 60 +
    0.00256 * cos((125.04 - 1934.136 * T) * rad)
  decl <- asin(sin(eps * rad) * sin(lam * rad)); y <- tan(eps * rad / 2)^2
  eqt <- 4 / rad * (y * sin(2 * L0 * rad) - 2 * e * sin(M * rad) + 4 * e * y * sin(M * rad) * cos(2 * L0 * rad) -
                    0.5 * y^2 * sin(4 * L0 * rad) - 1.25 * e^2 * sin(2 * M * rad))
  ha <- (((as.numeric(t) %% 86400) / 60 + eqt + 4 * lon) / 4 - 180) * rad
  zen <- acos(pmin(1, pmax(-1, sin(lat * rad) * sin(decl) + cos(lat * rad) * cos(decl) * cos(ha))))
  az <- atan2(sin(ha), cos(ha) * sin(lat * rad) - tan(decl) * cos(lat * rad)) / rad + 180
  data.frame(elev = 90 - zen / rad, az = az %% 360)
}

# Internal: masked normalised cross-correlation of A and B (matrices, NA = no data) for every shift up to
# max_lag: R[dy, dx] (rows: dy = -max_lag..max_lag) = cor(A(r, c), B(r + dy, c + dx)) over the cells
# where both have data; NA where fewer than min_n cells overlap. Zero-padded FFTs (no wrap-around).
ncc_fft <- function(A, B, max_lag, min_n = 1500, prepA = NULL) {
  nr <- nrow(A); nc <- ncol(A)
  P <- stats::nextn(nr + max_lag + 1); Q <- stats::nextn(nc + max_lag + 1)
  pad <- function(m) { o <- matrix(0, P, Q); o[seq_len(nr), seq_len(nc)] <- m; o }
  F <- function(m) stats::fft(pad(m))
  if (is.null(prepA)) prepA <- ncc_prep(A, max_lag)
  mb <- !is.na(B); B[!mb] <- 0
  fMB <- F(mb * 1); fB <- F(B); fB2 <- F(B^2)
  fMA <- prepA$fMA; fA <- prepA$fA; fA2 <- prepA$fA2
  lag <- -max_lag:max_lag; iy <- (lag %% P) + 1; ix <- (lag %% Q) + 1
  # the cross-correlations are real, so two of them are taken from one inverse FFT (real and imaginary
  # parts): 3 inverse FFTs instead of 6
  xc2 <- function(f1, f2) {
    z <- stats::fft(f1 + 1i * f2, inverse = TRUE)[iy, ix] / (P * Q)
    list(Re(z), Im(z))
  }
  a <- xc2(fMA * fMB, fA * fMB); n <- round(a[[1]]); Sa <- a[[2]]
  b <- xc2(fMA * fB, fA * fB); Sb <- b[[1]]; AB <- b[[2]]
  c2 <- xc2(fA2 * fMB, fMA * fB2)
  num <- AB - Sa * Sb / n
  den <- sqrt(pmax(c2[[1]] - Sa^2 / n, 0) * pmax(c2[[2]] - Sb^2 / n, 0))
  R <- num / den
  R[n < min_n | !is.finite(R)] <- NA
  R
}

# Internal: the FFTs of a reference A for ncc_fft() (the same reference is used for many scenes)
ncc_prep <- function(A, max_lag) {
  nr <- nrow(A); nc <- ncol(A)
  P <- stats::nextn(nr + max_lag + 1); Q <- stats::nextn(nc + max_lag + 1)
  pad <- function(m) { o <- matrix(0, P, Q); o[seq_len(nr), seq_len(nc)] <- m; o }
  ma <- !is.na(A); A[!ma] <- 0
  list(fMA = Conj(stats::fft(pad(ma * 1))), fA = Conj(stats::fft(pad(A))), fA2 = Conj(stats::fft(pad(A^2))))
}

# Internal: a group of scenes near the same day of the year against their shared references (runs on
# workers; base R and terra only). The references (terrain, water, the fingerprint of the reference
# scenes with the control left out) and their FFTs are prepared once per group, and the control scene
# (a reference scene of another sensor, in place, near the same day of the year) is tested once: it shows
# whether the references can recognise a scene of that season at all. Returns one row per scene.
locate_group <- function(job, dem_file, esaw_file, max_lag, local_px, z_min, z_agree, z_strong, z_control,
                         min_clear) {
  empty <- function(i, status = "unverified", note = NA_character_)
    data.frame(status = status, dx = 0L, dy = 0L, z = NA_real_, support = 0L, clear = NA_real_, snow = NA_real_,
               sun_elev = round(job$sun_elev[i], 1), z_terrain = NA_real_, z_water = NA_real_, z_fingerprint = NA_real_,
               z_control = NA_real_, quadrants = note)
  setup <- tryCatch({
    im <- terra::rast(job$files[1])
    nr <- terra::nrow(im); nc <- terra::ncol(im)
    mat <- function(v) matrix(v, nr, nc, byrow = TRUE)
    hp <- function(m) {
      r <- terra::rast(nrows = nr, ncols = nc, vals = as.vector(t(m)))
      mat(terra::values(r - terra::focal(r, w = 9, fun = "mean", na.rm = TRUE), mat = FALSE))
    }
    bands <- function(f) if (grepl("^L[CO]0[89]", basename(f))) c(g = "SR_B3", r = "SR_B4", n = "SR_B5", s = "SR_B6") else
      c(g = "SR_B2", r = "SR_B3", n = "SR_B4", s = "SR_B5")
    read_sc <- function(f) {
      r <- terra::rast(f)
      if (!terra::compareGeom(r, im, stopOnError = FALSE)) r <- terra::resample(r, im, method = "near")
      b <- bands(f)
      v <- terra::values(r[[b]]) * 2.75e-5 - 0.2
      qa <- terra::values(r[["QA_PIXEL"]], mat = FALSE)
      clear <- !is.na(qa) & bitwAnd(qa, 1L + 2L + 4L + 8L + 16L) == 0 & stats::complete.cases(v)
      ind <- function(a, z) { x <- (a - z) / (a + z); x[!is.finite(x) | abs(x) > 1] <- NA; x }
      ndsi <- ind(v[, b[["g"]]], v[, b[["s"]]]); ndvi <- ind(v[, b[["n"]]], v[, b[["r"]]])
      snow <- clear & !is.na(ndsi) & ndsi > 0.4
      list(g = v[, b[["g"]]], n = v[, b[["n"]]], ndsi = ndsi, ndvi = ndvi, clear = clear, snow = snow,
           clear_share = mean(clear), snow_share = if (any(clear)) mean(snow[clear]) else NA_real_)
    }
    # fixed references: terrain geometry, water
    dem <- terra::rast(dem_file)
    if (!terra::compareGeom(dem, im, stopOnError = FALSE)) dem <- terra::resample(dem, im, method = "bilinear")
    sl <- terra::terrain(dem, "slope", unit = "radians"); as <- terra::terrain(dem, "aspect", unit = "radians")
    wa <- terra::rast(esaw_file)
    if (!terra::compareGeom(wa, im, stopOnError = FALSE)) wa <- terra::resample(wa, im, method = "bilinear")
    W <- mat(terra::values(wa, mat = FALSE)); Wh <- hp(W)
    water_ok <- stats::sd(W, na.rm = TRUE) > 0.05
    Wprep <- if (water_ok) ncc_prep(Wh, max_lag) else NULL
    shade <- function(elev, az) {
      zz <- (90 - elev) * pi / 180; a <- az * pi / 180
      hp(mat(terra::values(cos(zz) * cos(sl) + sin(zz) * sin(sl) * cos(a - as), mat = FALSE)))
    }
    # fingerprint references: running means of the reference scenes (the control left out), odd/even years
    fs <- c("ndsi", "ndvi", "n")
    fp_ref <- list()
    refs <- job$refs; odd <- job$ref_odd
    ctrl <- if (length(refs) >= 4) job$control else NA_integer_
    use <- setdiff(seq_along(refs), ctrl)
    if (length(use) >= 3) {
      acc <- lapply(stats::setNames(fs, fs), function(f) list(s = 0, n = 0, so = 0, no = 0, se = 0, ne = 0))
      for (i in use) {
        x <- try(read_sc(refs[i]), silent = TRUE)
        if (inherits(x, "try-error")) next
        for (f in fs) {
          v <- x[[f]]; v[!x$clear | (f == "ndvi" & x$snow)] <- NA
          ok <- !is.na(v); v[!ok] <- 0
          q <- acc[[f]]; q$s <- q$s + v; q$n <- q$n + ok
          if (odd[i]) { q$so <- q$so + v; q$no <- q$no + ok } else { q$se <- q$se + v; q$ne <- q$ne + ok }
          acc[[f]] <- q
        }
      }
      for (f in fs) {
        q <- acc[[f]]
        if (length(q$s) == 1) next
        ref <- q$s / q$n; ref[q$n < 3] <- NA
        ro <- q$so / q$no; re <- q$se / q$ne; ro[q$no < 1] <- NA; re[q$ne < 1] <- NA
        rel <- suppressWarnings(stats::cor(as.vector(hp(mat(ro))), as.vector(hp(mat(re))), use = "complete.obs"))
        if (is.finite(rel) && rel >= 0.3 && stats::sd(ref, na.rm = TRUE) > 0.02) {
          A <- hp(mat(ref)); fp_ref[[f]] <- list(A = A, w = rel^2, prep = ncc_prep(A, max_lag))
        }
      }
    }
    # standardised correlation surfaces of one scene against every informative reference
    surfaces <- function(S, elev, az) {
      out <- list()
      xb <- if (isTRUE(S$snow_share >= 0.5)) S$g else S$n
      xb[!S$clear] <- NA
      out$terrain <- list(A = shade(elev, az), B = hp(mat(xb)))
      nb <- -S$n; nb[!S$clear | S$snow] <- NA
      if (water_ok && sum(!is.na(nb)) >= 1500) out$water <- list(A = Wh, B = hp(mat(nb)), prep = Wprep)
      fpl <- list()
      for (f in names(fp_ref)) {
        sc <- S[[f]]; sc[!S$clear | (f == "ndvi" & S$snow)] <- NA
        if (sum(!is.na(sc)) >= 1500) fpl[[f]] <- list(A = fp_ref[[f]]$A, B = hp(mat(sc)), w = fp_ref[[f]]$w, prep = fp_ref[[f]]$prep)
      }
      for (k in names(out)) out[[k]]$R <- ncc_fft(out[[k]]$A, out[[k]]$B, max_lag, prepA = out[[k]]$prep)
      if (length(fpl)) {
        Rs <- lapply(fpl, function(x) ncc_fft(x$A, x$B, max_lag, prepA = x$prep)); w <- vapply(fpl, `[[`, 0, "w")
        Rf <- Reduce(`+`, Map(function(R, w) { R[is.na(R)] <- 0; w * R }, Rs, w)) / sum(w)
        Rf[Reduce(`&`, lapply(Rs, is.na))] <- NA
        out$fingerprint <- list(R = Rf, parts = fpl[[which.max(w)]])
      }
      for (k in names(out)) {
        R <- out[[k]]$R
        # (1.4826 on top of mad(), which holds it already: one unit is about 1.5 robust SDs; z_min and the
        # other thresholds were set on this scale)
        out[[k]]$Z <- if (all(is.na(R))) NULL else
          (R - stats::median(R, na.rm = TRUE)) / max(1.4826 * stats::mad(R, na.rm = TRUE), 1e-3)
      }
      Filter(function(x) !is.null(x$Z), out)
    }
    lag <- -max_lag:max_lag; c0 <- max_lag + 1
    combine <- function(sf) Reduce(`+`, lapply(sf, function(x) { z <- x$Z; z[is.na(z)] <- 0; z })) / sqrt(length(sf))

    # control: how well do the references recognise an in-place scene of this season? (once per group)
    zc <- NA_real_
    if (!is.na(ctrl)) {
      C <- read_sc(refs[ctrl])
      if (C$clear_share >= min_clear) {
        sc <- surfaces(C, job$ctrl_elev, job$ctrl_az)
        if (length(sc)) { Zc <- combine(sc); near <- abs(row(Zc) - c0) <= local_px & abs(col(Zc) - c0) <= local_px; zc <- max(Zc[near]) }
      }
    }
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.character(setup))
    return(do.call(rbind, lapply(seq_along(job$files), function(i) empty(i, note = paste("error:", setup)))))

  one <- function(i) tryCatch({
    S <- read_sc(job$files[i])
    out <- empty(i)
    out$clear <- round(S$clear_share, 3); out$snow <- round(S$snow_share, 3)
    out$z_control <- round(zc, 1)
    if (sum(S$clear) < 1500) return(out)
    sf <- surfaces(S, job$sun_elev[i], job$sun_az[i])
    if (!length(sf)) return(out)
    for (k in names(sf)) out[[paste0("z_", k)]] <- round(max(sf[[k]]$Z, na.rm = TRUE), 1)
    Z <- combine(sf)
    k <- which(Z == max(Z), arr.ind = TRUE)[1, ]
    dy <- lag[k[1]]; dx <- lag[k[2]]
    own <- vapply(sf, function(x) {
      j <- which(x$Z == max(x$Z, na.rm = TRUE), arr.ind = TRUE)[1, ]
      c(max(x$Z, na.rm = TRUE), lag[j[2]], lag[j[1]])
    }, numeric(3))
    near_pk <- abs(own[2, ] - dx) <= 2 & abs(own[3, ] - dy) <= 2
    strong <- near_pk & own[1, ] >= z_min; weak <- near_pk & own[1, ] >= z_agree
    out$dx <- as.integer(dx); out$dy <- as.integer(dy); out$z <- round(Z[k[1], k[2]], 1); out$support <- sum(weak)
    # a peak is confirmed by one reference reaching z_min and another agreeing (z_agree), or by one
    # reaching z_strong
    confirmed <- (any(strong) && sum(weak) >= 2) || any(own[1, near_pk] >= z_strong)
    far <- max(abs(dx), abs(dy)) > local_px
    if (max(abs(dx), abs(dy)) >= max_lag - 1) confirmed <- FALSE      # a peak at the edge of the search
    quad_ok <- NA
    if (far && confirmed) {
      half_r <- nr %/% 2; half_c <- nc %/% 2
      qs <- list(list(r = 1:half_r, c = 1:half_c), list(r = 1:half_r, c = (half_c + 1):nc),
                 list(r = (half_r + 1):nr, c = 1:half_c), list(r = (half_r + 1):nr, c = (half_c + 1):nc))
      win <- 3
      qoff <- vapply(qs, function(q) {
        acc <- matrix(0, 2 * win + 1, 2 * win + 1); used <- 0
        for (nm in names(sf)) {
          s <- if (nm == "fingerprint") sf[[nm]]$parts else sf[[nm]]
          rq <- matrix(NA_real_, 2 * win + 1, 2 * win + 1)
          for (a in -win:win) for (b in -win:win) {
            yy <- q$r + dy + a; xx <- q$c + dx + b
            okr <- yy >= 1 & yy <= nr; okc <- xx >= 1 & xx <= nc
            av <- s$A[q$r[okr], q$c[okc]]; bv <- s$B[yy[okr], xx[okc]]
            ok <- !is.na(av) & !is.na(bv)
            if (sum(ok) >= 300) rq[a + win + 1, b + win + 1] <- stats::cor(av[ok], bv[ok])
          }
          if (sum(is.finite(rq)) > 10 && diff(range(rq, na.rm = TRUE)) > 0.05) {
            rq[!is.finite(rq)] <- min(rq, na.rm = TRUE); acc <- acc + (rq - mean(rq)) / stats::sd(as.vector(rq)); used <- used + 1
          }
        }
        if (!used) return(c(NA, NA))
        j <- which(acc == max(acc), arr.ind = TRUE)[1, ]
        c(j[2] - win - 1, j[1] - win - 1)
      }, numeric(2))
      have <- !is.na(qoff[1, ])
      out$quadrants <- paste(ifelse(have, sprintf("%+d,%+d", qoff[1, ], qoff[2, ]), "-"), collapse = " ")
      quad_ok <- sum(have) < 2 || sum(apply(abs(qoff[, have, drop = FALSE]) <= 1, 2, all)) >= max(2, sum(have) - 1)
    }
    # no match: the references recognise an in-place scene of this season (control), this scene is clear
    # enough, and it has no peak anywhere
    no_peak <- out$z < z_min || !confirmed
    recognisable <- is.finite(zc) && zc >= z_control && S$clear_share >= min_clear
    out$status <- if (!far && out$z >= z_min) "in place" else
      if (far && confirmed && isTRUE(quad_ok)) "relocated" else
      if (far && confirmed && isFALSE(quad_ok)) "no match" else
      if (no_peak && recognisable) "no match" else "unverified"
    out
  }, error = function(e) empty(i, note = paste("error:", conditionMessage(e))))
  do.call(rbind, lapply(seq_along(job$files), one))
}

# Internal: download every WRS row of a scene's acquisition again so that the content that lies dx
# columns east and dy rows south of its place is written on the area's grid; mosaicked and replacing
# the scene's image (its classification is deleted, so that it is classified again)
relocate_scene <- function(file, dx, dy, img_dir, tmpl) {
  reso <- terra::res(tmpl)[1]
  e <- unname(as.vector(terra::ext(tmpl)))               # xmin, xmax, ymin, ymax (unnamed: c(xmin = e[1]) would be "xmin.xmin")
  offset <- c(dx * reso, -dy * reso)                     # map units: east, north
  p <- strsplit(file, "_")[[1]]
  sat_map <- c(LT04 = "landsat-4", LT05 = "landsat-5", LE07 = "landsat-7", LC08 = "landsat-8", LC09 = "landsat-9")
  day <- as.Date(p[4], "%Y%m%d")
  aoi <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = e[1] + offset[1], xmax = e[2] + offset[1],
                                                  ymin = e[3] + offset[2], ymax = e[4] + offset[2]),
                                                crs = sf::st_crs(terra::crs(tmpl)))))
  it <- stac_search_all("landsat-c2-l2", aoi, day, day)
  it <- rstac::items_filter(it, filter_fn = function(x) {
    x$properties$platform == sat_map[[p[1]]] &&
      sprintf("%03d", as.integer(x$properties$`landsat:wrs_path`)) == substr(p[3], 1, 3)
  })
  if (!length(it$features)) stop("the acquisition was not found in the catalogue")
  it <- rstac::assets_select(it, asset_names = c("coastal", "blue", "green", "red", "nir08", "swir16", "swir22",
                                                 "lwir", "lwir11", "qa_pixel", "qa_radsat"))
  tmp_dir <- file.path(img_dir, "relocate_tmp"); dir.create(tmp_dir, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  aoi0 <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4]),
                                                 crs = sf::st_crs(terra::crs(tmpl)))))
  res <- lapply(it$features, process_feature, area_landsat_dir = tmp_dir, aoi = aoi0, exte = e, reso = reso,
                offset = offset)
  ok <- vapply(res, function(x) x$status %in% c("SUCCESS", "EXISTS"), logical(1))
  if (!any(ok)) stop(res[[1]]$message)
  parts <- file.path(tmp_dir, vapply(res[ok], `[[`, "", "file"))
  new <- if (length(parts) == 1) parts else {
    f <- file.path(tmp_dir, "mosaic.tif")
    mosaic_landsat(parts, f)
    f
  }
  chk <- terra::rast(new)
  if (!terra::compareGeom(chk, tmpl, stopOnError = FALSE)) stop("the relocated image is not on the area's grid")
  if (!file.copy(new, file.path(img_dir, file), overwrite = TRUE)) stop("could not replace ", file)
  drop_stale_classifications(img_dir, file)
  invisible(TRUE)
}

# Internal: apply fun to xs on `workers` R processes (sequentially for 1); fun is sent without the package
# namespace and may use only base R and terra
run_workers <- function(xs, fun, workers = 1, ...) {
  workers <- max(1L, min(as.integer(workers), length(xs)))
  if (workers == 1) return(lapply(xs, fun, ...))
  environment(fun) <- globalenv()
  helper <- new.env(parent = globalenv())
  for (nm in c("ncc_fft", "ncc_prep")) { f <- get(nm); environment(f) <- globalenv(); assign(nm, f, envir = helper) }
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, c("ncc_fft", "ncc_prep"), envir = helper)
  parallel::clusterEvalQ(cl, { requireNamespace("terra", quietly = TRUE); NULL })
  parallel::parLapplyLB(cl, xs, fun, ...)
}
