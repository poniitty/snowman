# ==========================================================================
# The predictors of the Landsat classifiers: calculated for an image by landsat_feature_stack() (rasters)
# and landsat_prep_predictors() (band pairs etc. on the pixel table), the same way for the classification
# (classify_landsat()) and for training data, and the check that a model file fits them
# (check_landsat_model()). The counterparts for Sentinel-2 are in classify_sentinel2.R.
# ==========================================================================

# Internal: the classifier (and training sensor) of a satellite: Landsat 4-5 TM, 7 ETM+, 8-9 OLI
landsat_sensor <- function(satid) {
  s <- c(LT04 = "TM05", LT05 = "TM05", LE07 = "LE07", LC08 = "LC08", LC09 = "LC08")[satid]
  if (anyNA(s)) stop("Not a Landsat 4-9 image: ", paste(satid, collapse = ", "), call. = FALSE)
  unname(s)
}

# Internal: names of all predictors that can be calculated for a sensor. TM and ETM+ have no coastal band (B1), and so
# no difference from its median, except in the shifted pairs of the older models (see model_median_pairs()).
landsat_predictor_names <- function(sensor, shifted = FALSE) {
  bands <- paste0("B", if (sensor == "LC08") 1:7 else 2:7)
  lay <- c(bands,
           paste0(rep(c("B2", "B5", "B7"), each = 4), c("_tpi", "_min5", "_max5", "_std5")),
           paste0(c("cirrus", "cloud", "cshadow", "snow", "clear", "water"), "_probs5"), "cloud_probs25",
           paste0("mr_diff_", if (shifted) paste0("B", 1:7) else bands), "mr_diff_B5_std5", "mr_diff_B7_std5",
           "ndvi", "ndsi", "kbri", "swm", "bitm", "slope", "hillshade", "esalc", "esaw")
  c(lay, landsat_pairs(lay)$name)
}

#' Predictors of the Landsat Classifier as a Raster Stack
#'
#' Calculates the predictors of the Landsat classifiers for one image: the bands, their focal statistics, the
#' proportions of the quality classes in the surroundings, the differences from the monthly median image, the
#' median indices, land cover, water share, slope and hillshade. [classify_landsat()] uses this function; use it
#' also to gather training data (extract the stack at the training points, then [landsat_prep_predictors()]), so
#' that a model gets exactly the same predictors in training and in classification.
#'
#' @param file File name of the image (e.g. `LT05_L2SP_196011_19950520_20200912_02_T1_093000GMT.tif`).
#' @param image_dir Directory of the images (`<base_landsat_dir>/<site_name>/imagery`).
#' @param predictor_dir Directory with the files of [calc_predictors()]
#' (`<base_landsat_dir>/<site_name>/predictors`).
#' @param vars Names of the predictors that are needed (e.g. `model$vars`; band pairs included). NULL (default): all.
#' @param median_pairs The image band that is subtracted from each band of the median image: `"own"` (default), the
#' same band; `"shifted"`, the next one, as in the training data of the TM and ETM+ models made until December
#' 2026.
#' @param flat_slope Ground less steep than this (degrees) counts as flat, water or land: its slope is 0 and its hillshade that
#' of level ground (the sine of the sun's elevation). Default 2. NULL: as for the models made until December 2026 (without
#' `info$flat_slope`), slope is 0 and hillshade the median of the landscape where ESA WorldCover has more than 20 % water.
#' @return A SpatRaster with the quality flags (`QA`, NA where a band has no data), the bands (`B1`-`B7`, with the
#' names of the OLI bands; no `B1` for TM and ETM+) and the predictors, or NULL if at most 100 pixels have data.
#' @examples
#' \dontrun{
#' # training data: the predictors of one image at points (a SpatVector) with the observed classes
#' st <- landsat_feature_stack(f, "sites/furka/imagery", "sites/furka/predictors")
#' d <- landsat_prep_predictors(terra::extract(st, points, ID = FALSE))
#' }
#' @export
landsat_feature_stack <- function(file, image_dir, predictor_dir, vars = NULL, median_pairs = c("own", "shifted"),
                                  flat_slope = 2) {
  shifted <- match.arg(median_pairs) == "shifted"
  satid <- substr(file, 1, 4)
  sensor <- landsat_sensor(satid)
  if (is.null(vars)) vars <- landsat_predictor_names(sensor, shifted)
  # Only the predictors in `vars` are calculated (each layer below is skipped otherwise)
  uses <- function(pattern) any(grepl(pattern, vars, fixed = TRUE))
  static <- function(f) terra::rast(file.path(predictor_dir, f))

  r <- landsat_bands(terra::rast(file.path(image_dir, file)), satid, b1 = 0)
  # Mask pixels with QA value of 0
  r[r[["QA"]] == 0] <- NA
  if (sensor == "LC08") r <- fill_dark_bands(r)
  if (sum(!is.na(terra::values(r[[1]]))) <= 100) return(NULL)

  # Map layers
  if ("esalc" %in% vars) r[["esalc"]] <- static("ESALC.tif")
  if ("esaw" %in% vars) r[["esaw"]] <- static("ESAW.tif")
  if (any(c("slope", "hillshade") %in% vars)) {
    sun <- function(dem) {
      cen <- st_coordinates(st_transform(st_centroid(st_as_sfc(st_bbox(dem))), 4326))
      landsat_sun(file, lon = cen[1, "X"], lat = cen[1, "Y"])
    }
    ter <- model_terrain(terra::rast(dem_path(predictor_dir)), static("slope.tif") / 100, sun, vars, flat_slope,
                         function() static("ESAW.tif"))
    for (nm in names(ter)) r[[nm]] <- ter[[nm]]
  }

  # Differences from the median image
  extra <- list()
  if (uses("mr_diff")) {
    mo <- lubridate::month(lubridate::ymd(stringr::str_split(file, "_")[[1]][4]))
    # Use the median image of the same month, or of the nearest available
    # month (circular distance, so December is next to January)
    mr_files <- list.files(predictor_dir, pattern = "^medianlandsat_[0-9]+\\.tif$")
    if (length(mr_files) == 0) {
      stop("No medianlandsat_*.tif files found. Run calc_predictors() first.")
    }
    avail_mo <- as.numeric(gsub("medianlandsat_|\\.tif", "", mr_files))
    mo_dist <- pmin(abs(avail_mo - mo), 12 - abs(avail_mo - mo))
    mr <- static(paste0("medianlandsat_", avail_mo[which.min(mo_dist)], ".tif"))

    # Median image minus the image. Only the differences in `vars` are calculated.
    img_layers <- if (shifted) c(paste0("B", 2:7), "B10") else paste0("B", 1:7)
    md_names <- paste0("mr_diff_B", 1:7)
    # The surface temperature of Collection 2 is missing wherever its emissivity source (ASTER GED) has no
    # data: the same blocks of pixels in every scene, up to ~10 % of a site. The shifted pairs use it, so those
    # pixels had no class in any TM / ETM+ scene. The gaps are filled from the surroundings; an image without any
    # temperature gets 0, the value of a missing temperature in the training data of the time.
    if ("B10" %in% img_layers[md_names %in% vars]) {
      r[["B10"]] <- fill_from_near(r[["B10"]], !is.na(r[["B5"]]), none = 0)
    }
    for (k in which(md_names %in% vars)) {
      extra[[md_names[k]]] <- stats::setNames(mr[[k]] - r[[img_layers[k]]], md_names[k])
    }
    for (b in c("B5", "B7")) {
      nm <- paste0("mr_diff_", b, "_std5")
      if (uses(nm)) {
        extra[[nm]] <- stats::setNames(terra::focal(r[[b]], w = 5, fun = "sd") - terra::focal(mr[[b]], w = 5, fun = "sd"), nm)
      }
    }
  }

  # Median indices
  mi_names <- intersect(c("ndvi", "ndsi", "kbri", "swm", "bitm"), vars)
  if (length(mi_names)) extra[["mi"]] <- static("medianindices.tif")[[mi_names]]

  # Focal statistics (used directly, or in a pair such as B5_min5_B7_min5)
  filter <- matrix(1, nrow = 5, ncol = 5)
  filter[ceiling(length(filter) / 2)] <- 0
  vars_no_md <- gsub("mr_diff_B[57]_std5", "", vars)       # (mr_diff_B5_std5 is not B5_std5)
  in_vars <- function(nm) any(grepl(paste0("(^|_)", nm, "(_|$)"), vars_no_md))
  for (b in c("B2", "B5", "B7")) {
    nm <- paste0(b, "_tpi")
    if (in_vars(nm)) {
      r[[nm]] <- r[[b]] - terra::focal(r[[b]], w = filter, fun = mean, na.policy = "omit", na.rm = TRUE)
    }
  }
  for (st in c("min", "max", "sd")) {
    for (b in c("B2", "B5", "B7")) {
      nm <- paste0(b, "_", if (st == "sd") "std" else st, "5")
      if (in_vars(nm)) r[[nm]] <- terra::focal(r[[b]], w = 5, fun = st, na.policy = "omit", na.rm = TRUE)
    }
  }

  # Proportions of QA classes in the surroundings (pixels without data count as 0)
  probs_used <- intersect(c(paste0(c("cirrus", "cloud", "cshadow", "snow", "clear", "water"), "_probs5"),
                            "cloud_probs25"), vars)
  if (length(probs_used)) {
    qa_vals <- as.integer(terra::values(r[["QA"]], mat = FALSE))
    qa_bits <- c(cirrus = 3L, cloud = 4L, cshadow = 5L, snow = 6L, clear = 7L, water = 8L)
    share <- function(k, size) {
      b <- bitwAnd(bitwShiftR(qa_vals, qa_bits[[k]] - 1L), 1L)
      b[is.na(b)] <- 0L
      x <- r[[1]]
      terra::values(x) <- b
      w <- terra::focalMat(terra::rast(ncols = 180, nrows = 180, xmin = 0), size, "circle")
      w[w > 0] <- 1
      terra::focal(x, w = w, fun = "mean", na.policy = "omit", na.rm = TRUE)
    }
    for (nm in probs_used) {
      r[[nm]] <- share(sub("_probs.*", "", nm), as.numeric(sub(".*_probs", "", nm)))
    }
  }

  if (length(extra)) r <- c(r, terra::rast(unname(extra)))
  # No data in a band: no class
  for (b in paste0("B", 1:7)) r[["QA"]][is.na(r[[b]])] <- NA
  keep <- unique(c("QA", paste0("B", if (sensor == "LC08") 1:7 else 2:7), vars, setdiff(pair_layers_landsat, "B1")))
  r[[intersect(names(r), keep)]]
}

#' Prepare the Landsat Pixel Table for the Classifier
#'
#' Adds the normalised differences between the pairs of bands and focal statistics, replaces NaN with 0 and missing
#' focal statistics with 0, and makes `esalc` a factor with fixed levels. Used both for model training and in
#' [classify_landsat()].
#'
#' @details In Landsat 8-9 images a visible or near infrared band can be 0 at very dark pixels (deep shade, dark water) that
#' were seen: [landsat_feature_stack()] sets it to 1, the darkest value, where the shortwave infrared bands have data.
#'
#' @param d A data frame of the layers of [landsat_feature_stack()] (pixels or training points), with `esalc` as the
#' codes of ESA WorldCover (10, 20, ..., 100).
#' @param vars Optional names of the model predictors: only the band pairs among them are added.
#' @return The data frame with the added columns.
#' @export
landsat_prep_predictors <- function(d, vars = NULL) prep_predictors(d, landsat_pairs, vars)

# Internal: the layers of the Landsat band pairs (normalised differences), in the order the models were
# trained with: a pair of layers a and b (a before b) is named "a_b"
pair_layers_landsat <- c("B1", "B2", "B3", "B4", "B5", "B6", "B7",
                         "B5_min5", "B7_min5", "B5_max5", "B7_max5", "B5_std5", "B7_std5",
                         "mr_diff_B5_std5", "mr_diff_B7_std5")
landsat_pairs <- function(nms) name_pairs(pair_layers_landsat[pair_layers_landsat %in% nms])

# Internal: all pairs of the layers (a before b, named "a_b")
name_pairs <- function(layers) {
  if (length(layers) < 2) return(data.frame(a = character(0), b = character(0), name = character(0)))
  cb <- utils::combn(layers, 2)
  data.frame(a = cb[1, ], b = cb[2, ], name = paste(cb[1, ], cb[2, ], sep = "_"), stringsAsFactors = FALSE)
}

# Internal: the pixel table of a classifier (Landsat, Sentinel-2): band pairs, NaN and missing focal statistics as 0,
# land cover as a factor
prep_predictors <- function(d, pairs, vars = NULL) {
  d <- as.data.frame(d)
  pr <- pairs(names(d))
  if (!is.null(vars)) pr <- pr[pr$name %in% vars, , drop = FALSE]
  for (k in seq_len(nrow(pr))) {
    a <- d[[pr$a[k]]]
    b <- d[[pr$b[k]]]
    d[[pr$name[k]]] <- (a - b) / (a + b)
  }
  num <- vapply(d, is.numeric, logical(1))
  d[num] <- lapply(d[num], function(x) { x[is.nan(x)] <- 0; x })
  fz <- grepl("_tpi$|_std5", names(d)) & num
  d[fz] <- lapply(d[fz], function(x) { x[is.na(x)] <- 0; x })
  if ("esalc" %in% names(d)) d$esalc <- factor(d$esalc, levels = s2_esa_levels)
  d
}

#' Check That a Model Fits the Landsat Classification
#'
#' Checks that [classify_landsat()] gives a model the predictors it was trained with: all of them can be calculated
#' for the sensor, they have the same names and order inside the model, their values were in the same units, the
#' classes are known, the bands of the median image are paired as in the training data, and the model predicts.
#' [classify_landsat()] checks every model before it uses it; run it yourself on a newly trained model.
#'
#' @param model Path of the model file (`latest_TM05.rds`, `latest_LE07.rds`, `latest_LC08.rds`), or the model object.
#' @param sensor "TM05" (Landsat 4-5), "LE07" (Landsat 7) or "LC08" (Landsat 8-9). NULL (default): as noted in the model
#' (`model$info$sensor`), otherwise from the file name.
#' @param quiet TRUE: no message when the model fits.
#' @return The model, invisibly. An error that lists what does not fit, if anything.
#' @export
check_landsat_model <- function(model, sensor = NULL, quiet = FALSE) {
  label <- if (is.character(model)) basename(model) else "The model"
  mod <- s2_model_check(if (is.character(model)) readRDS(model) else model)
  noted <- mod$info$sensor
  if (is.null(sensor)) sensor <- if (is.null(noted)) sub("^latest_(.*)\\.rds$", "\\1", label) else noted
  if (!sensor %in% c("TM05", "LE07", "LC08")) {
    stop("Give the sensor of the model: \"TM05\", \"LE07\" or \"LC08\"", call. = FALSE)
  }
  pairs <- model_median_pairs(mod, sensor)
  bad <- character(0)
  fits <- function(ok, ...) if (!isTRUE(ok)) bad <<- c(bad, paste0(...))

  fits(is.null(noted) || noted == sensor, "it was trained for ", noted, ", not for ", sensor)
  unknown <- setdiff(mod$vars, landsat_predictor_names(sensor, pairs == "shifted"))
  fits(!length(unknown), "predictors that snowman does not calculate for ", sensor, ": ", paste(unknown, collapse = ", "))
  fits(all(mod$classes %in% 1:5) && all(c("1", "3") %in% mod$classes),
       "its classes are ", paste(mod$classes, collapse = ", "), " (1 land, 2 water, 3 snow, 4 cloud, 5 artifact expected)")

  seen <- seen_median_pairs(mod)
  fits(is.na(seen) || seen == pairs, "in its training data the median bands were paired as \"", seen, "\", not as \"", pairs, "\"")
  if (mod$type == "lightgbm") {
    txt <- lgb_text(mod)
    fits(as.integer(txt("num_class")) == length(mod$classes), "the number of classes differs from `classes`")
    same <- identical(txt("feature_names"), mod$vars)
    fits(same, "the predictors inside the model have other names or another order than `vars`")
    # the range of each predictor in the training data, against the values snowman gives it
    rng <- lapply(strsplit(gsub("\\[|\\]", "", txt("feature_infos")), ":"), function(x) range(suppressWarnings(as.numeric(x))))
    lim <- predictor_limits(mod$vars)
    for (k in if (same) which(vapply(rng, function(x) !anyNA(x), logical(1)) & !is.na(lim$lo))) {
      fits(rng[[k]][1] >= lim$lo[k] - 1e-6 && rng[[k]][2] <= lim$hi[k] + 1e-6 && max(abs(rng[[k]])) >= lim$reach[k],
           mod$vars[k], " was between ", signif(rng[[k]][1], 4), " and ", signif(rng[[k]][2], 4),
           " in the training data; snowman gives ", lim$what[k])
    }
  }

  if (!length(bad)) {                                       # does it predict?
    d <- as.data.frame(stats::setNames(rep(list(0.5), length(mod$vars)), mod$vars))
    if ("esalc" %in% mod$vars) d$esalc <- factor(30, levels = s2_esa_levels)
    p <- tryCatch(s2_predict_probs(mod, d), error = function(e) conditionMessage(e))
    fits(is.matrix(p) && identical(colnames(p), mod$classes) && all(is.finite(p)) && abs(sum(p) - 1) < 1e-6,
         "it cannot predict", if (is.character(p)) paste0(": ", p))
  }
  fs <- mod$info$flat_slope
  fits(is.null(fs) || (is.numeric(fs) && length(fs) == 1 && is.finite(fs) && fs >= 0 && fs < 30),
       "its info$flat_slope is not a slope in degrees")
  if (length(bad)) {
    stop(label, " does not fit the predictors of snowman ", utils::packageVersion("snowman"), ":\n- ",
         paste(bad, collapse = "\n- "), call. = FALSE)
  }
  if (!quiet) {
    message(label, " (", sensor, ", ", mod$type, ") fits snowman ", utils::packageVersion("snowman"), ": ", length(mod$vars),
            " predictors, classes ", paste(mod$classes, collapse = ", "),
            if (pairs == "shifted") paste0(". Its median bands are paired one band off, as in the training data until December 2026; ",
                                           "classify_landsat() does the same, but train it anew"))
  }
  invisible(mod)
}

# Internal: reads the values of a key ("feature_names=...") from the text of a LightGBM model (all trees together)
lgb_text <- function(mod) {
  txt <- strsplit(mod$model, "\n", fixed = TRUE)[[1]]
  function(key) unlist(strsplit(sub("^[^=]*=", "", txt[startsWith(txt, paste0(key, "="))]), " ", fixed = TRUE))
}

# Internal: lowest and highest value that snowman gives a predictor, and the size that some value of training data in the
# same unit reaches (NA: no fixed range)
predictor_limits <- function(vars) {
  out <- data.frame(lo = rep(NA_real_, length(vars)), hi = NA_real_, reach = NA_real_, what = "")
  set <- function(pattern, lo, hi, reach, what) {
    k <- grepl(pattern, vars)
    out[k, ] <<- data.frame(lo, hi, reach, what)[rep(1, sum(k)), ]
  }
  set("^B[1-7](_(min5|max5))?$", 0, 65535, 100, "the digital numbers of Collection 2 Level 2")
  set("^mr_diff_B[1-7]$", -65535, 65535, 100, "differences of digital numbers of Collection 2 Level 2")
  set("_probs(5|25)$|^esaw$", 0, 1, 0, "shares between 0 and 1")
  set("^slope$", 0, 90, 2, "degrees")
  set("^hillshade$", -1, 1, 0, "values between -1 and 1")
  set("^(ndvi|ndsi)$", -1, 1, 0, "values between -1 and 1")
  set("^esalc$", -1, length(s2_esa_levels) - 1, 0, "the place of the class in the ESA WorldCover legend (0 to 10)")
  out
}

# Internal: which image band the training data of a model subtracted from each band of the median image. "own": the
# same band, as it should be. "shifted": in the training data of the Landsat 4-7 models made until December 2026 (the
# random forests of April 2025, the LightGBM models of November) the images had no B1 layer, so the 7 median bands were
# paired with the layers B2, B3, B4, B5, B6, B7 and B10 by mistake: mr_diff_B7 is the median B7 minus the surface
# temperature. Those models need the same pairs in the classification. New models say it themselves
# (info$median_pairs); the older ones are known by their split points, or else by mr_diff_B1, which TM and ETM+ do not have.
model_median_pairs <- function(mod, sensor) {
  if (sensor == "LC08") return("own")
  if (!is.null(mod$info$median_pairs)) return(mod$info$median_pairs)
  seen <- seen_median_pairs(mod)
  if (!is.na(seen)) seen else if ("mr_diff_B1" %in% mod$vars) "shifted" else "own"
}
# the pairs as the split points of mr_diff_B7 show them: near 0, or about -28000 where the temperature was subtracted (NA:
# not known)
seen_median_pairs <- function(mod) {
  if (mod$type != "lightgbm" || !"mr_diff_B7" %in% mod$vars) return(NA_character_)
  txt <- lgb_text(mod)
  x <- as.numeric(txt("threshold"))[as.numeric(txt("split_feature")) == match("mr_diff_B7", mod$vars) - 1]
  if (!length(x)) NA_character_ else if (stats::median(x) < -15000) "shifted" else "own"
}

# Internal: the layers of a Landsat image (SR_*, ST_*, QA_PIXEL, QA_RADSAT, in this order) under the names of the
# OLI bands: B1-B7, B10 (surface temperature), QA, RADSAT. TM and ETM+ have no coastal band: B1 gets the
# value `b1`. The few scenes without a surface temperature product (L2SR instead of L2SP in the name) have one
# layer less: B10 is empty there.
landsat_bands <- function(r, satid, b1 = NA) {
  const <- function(v) { x <- r[[1]]; x[] <- v; x }
  oli <- satid %in% c("LC08", "LC09")
  n <- terra::nlyr(r)
  if (n == 8 + oli && !any(grepl("^ST_", names(r)))) r <- c(r[[seq_len(n - 2)]], const(NA), r[[(n - 1):n]])
  if (!oli) r <- c(const(b1), r)
  names(r) <- c("B1", "B2", "B3", "B4", "B5", "B6", "B7", "B10", "QA", "RADSAT")
  r
}

# Internal: slope (degrees) and hillshade as a model needs them; dem: elevation on the grid of the image; slope: slope.tif;
# sun: function(dem) that gives the sun's position (elev, az). flat_slope, a number: ground less steep than this is flat,
# water or land, with slope 0 and the hillshade of level ground, so that neither the artefacts that some elevation models have
# on water nor a water mask reach the model (slope from the DEM: slope.tif of snowman before 0.5.0 is 0 on the
# water of WorldCover). NULL: the models made until December 2026 were trained with that water mask.
model_terrain <- function(dem, slope, sun, vars, flat_slope = 2, esaw) {
  out <- list()
  tan_dem <- terra::terrain(dem, "slope", unit = "radians")
  if (is.null(flat_slope)) {
    mask <- esaw() > 0.2
    slope[mask] <- 0
  } else {
    slope <- terra::cover(tan_dem * 180 / pi, slope)          # (the outermost pixels have no slope from the DEM)
    flat <- slope < flat_slope
  }
  if ("hillshade" %in% vars) {
    s <- sun(dem)
    hill <- terra::shade(tan_dem, terra::terrain(dem, "aspect", unit = "radians"), s$elev, s$az)
    if (is.null(flat_slope)) {
      hill[mask] <- stats::median(terra::values(hill, mat = FALSE), na.rm = TRUE)
    } else {
      hill <- terra::ifel(flat, sin(s$elev * pi / 180), hill)
    }
    out$hillshade <- fill_missing(hill)
  }
  if ("slope" %in% vars) out$slope <- if (is.null(flat_slope)) slope else terra::ifel(flat, 0, slope)
  out
}

# Internal: the darkest pixels of Landsat 8-9. The atmospheric correction can take so much off the visible and near infrared
# bands of deep shade and dark water that the reflectance falls below -0.2, the lowest value of the scale; it is stored as
# 0, which also means "no data". Where both shortwave infrared bands have data the pixel was seen, and such a band gets
# the darkest value, 1. (Real gaps have no data in any band. In TM and ETM+ images this does not occur.)
fill_dark_bands <- function(r) {
  seen <- !is.na(r[["B6"]]) & !is.na(r[["B7"]])
  for (b in paste0("B", 1:5)) r[[b]] <- terra::ifel(is.na(r[[b]]) & seen, 1, r[[b]])
  r
}

# Internal: fill the missing cells of a layer inside `where` from their surroundings: means over blocks of 5,
# 15, 45, ... cells, interpolated to the cells, the finest block size that has data near the cell. A layer
# without any data gets the value `none`.
fill_from_near <- function(x, where, none = NA) {
  need <- terra::ifel(is.na(x) & where, 1, NA)
  if (terra::global(need, "notNA")[1, 1] == 0) return(x)
  if (terra::global(x, "notNA")[1, 1] == 0) return(stats::setNames(terra::ifel(where, none, NA), names(x)))
  out <- x
  f <- 5
  repeat {
    a <- terra::aggregate(x, f, "mean", na.rm = TRUE)
    b <- terra::resample(a, x, method = "bilinear")
    out <- terra::ifel(is.na(out) & where, b, out)
    left <- terra::global(terra::ifel(is.na(out) & where, 1, NA), "notNA")[1, 1]
    if (left == 0) break
    if (f >= max(dim(x)[1:2])) {                              # corners the interpolation does not reach
      out <- terra::ifel(is.na(out) & where, terra::global(x, "mean", na.rm = TRUE)[1, 1], out)
      break
    }
    f <- f * 3
  }
  names(out) <- names(x)
  out
}
