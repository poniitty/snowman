#' Classify Landsat Imagery
#'
#' This function classifies Landsat imagery using pretrained models. It processes the input image data frame,
#' applies the models, and generates classification rasters.
#'
#' @param image_df A tibble, the output from the `extract_landsat` or `search_image_df` functions.
#' @param site_name A character string representing the name of the site.
#' @param base_landsat_dir A character string representing the base directory for Landsat imagery.
#' @param model_dir Optional directory with your own `latest_TM05.rds`, `latest_LE07.rds` and/or
#' `latest_LC08.rds` (e.g. downloaded with [download_model()] or trained yourself). NULL (default), or a
#' model missing from the directory: the models included in snowman ([snowman_model_file()]).
#' @param workers Number of images classified in parallel; at most the cores available to the R
#' session (`parallelly::availableCores()`) are used.
#' @param force Logical, if TRUE classification will be run also for images with previously classified.
#' @return Invisibly, the file names of the classified images (a count is printed as a message).
#' @examples
#' \dontrun{
#' # The full workflow
#' library(snowman)
#' library(terra)
#' 
#' # Set the number of cores
#' n_workers <- 4
#' 
#' # Replace with your own path where all data will be downloaded
#' base_landsat_path <- "C:/MyTemp/RS/"
#' 
#' site <- "Sierra_nevada" # Name of the AOI
#' aoi_point <- list(lon = -3.311665, lat = 37.053188) # center point of AOI
#' 
#' # Download Landsat-8 imagery
#' image_df <- extract_landsat(aoi = aoi_point,
#'                             site_name = site,
#'                             base_landsat_dir = base_landsat_path,
#'                             sats = "LC08",
#'                             workers = n_workers)
#' 
#' # Calculate other geospatial information for the classifier
#' calc_predictors(image_df, site_name = site, base_landsat_dir = base_landsat_path)
#' 
#' # Run the classification across imagery (with the models that come with the package)
#' lss <- classify_landsat(image_df, 
#'                         site_name = site, 
#'                         base_landsat_dir = base_landsat_path,
#'                         workers = n_workers)
#' 
#' # Calculate snow variables over the AOI based on the classified imagery
#' snow_vars <- calc_snow_variables(image_df, 
#'                                  site_name = site, 
#'                                  base_landsat_dir = base_landsat_path, 
#'                                  workers = n_workers)
#' 
#' # Plot one of the resulting layers
#' plot(snow_vars$scd, col = rev(topo.colors(100)), 
#'      main = "Snow cover duration in Sierra Nevada")
#' 
#' # The result is also written to <base_landsat_path>/<site>/snow_variables.tif
#' }
#' @export
#' @import rstac dplyr sf terra lubridate stringr parallel tibble
classify_landsat <- function(image_df, site_name, base_landsat_dir, model_dir = NULL, workers = 1, force = FALSE) {
  # Define directories for predictors and classifications
  predictor_dir <- paste0(base_landsat_dir, "/", site_name, "/predictors")
  class_landsat_dir <- paste0(base_landsat_dir, "/", site_name, "/classifications")
  
  # Create the classifications directory if it does not exist
  if (!dir.exists(class_landsat_dir)) {
    dir.create(class_landsat_dir)
  }
  
  tifs <- list.files(class_landsat_dir, pattern = ".tif$")
  
  if(!force){
    image_df <- image_df %>% 
      dplyr::filter(!file %in% tifs)
  }
  
  image_df <- present_scenes(image_df, file.path(base_landsat_dir, site_name, "imagery"), "classifying")
  if(nrow(image_df) == 0 & !force){
    message("All imagery classified previously!")
    return(NULL)
  }
  
  
  # Load pretrained models
  if(any(c("LT05","LT04") %in% unique(image_df$satid))){
    mod5 <- s2_model_check(readRDS(snowman_model_file("TM05", model_dir)))
  } else {
    mod5 <- NULL
  }
  if(any(c("LE07") %in% unique(image_df$satid))){
    mod7 <- s2_model_check(readRDS(snowman_model_file("LE07", model_dir)))
  } else {
    mod7 <- NULL
  }
  if(any(c("LC08","LC09") %in% unique(image_df$satid))){
    mod8 <- s2_model_check(readRDS(snowman_model_file("LC08", model_dir)))
  } else {
    mod8 <- NULL
  }
  # which models classify these images: a line per model in classifications/classifier_models.csv
  used <- c(TM05 = !is.null(mod5), LE07 = !is.null(mod7), LC08 = !is.null(mod8))
  n_img <- c(TM05 = sum(image_df$satid %in% c("LT05", "LT04")), LE07 = sum(image_df$satid %in% "LE07"),
             LC08 = sum(image_df$satid %in% c("LC08", "LC09")))
  record_classifier_models(class_landsat_dir, vapply(names(used)[used], snowman_model_file, "", model_dir = model_dir),
                           n_img[used], force)
  
  if(nrow(image_df) <= 10){
    message(paste0("Only ", nrow(image_df), " images to classify. Forced to sequential job!"))
    
    lss <- lapply(image_df$file, function(f) {
      safe_classify(
        imageid = f, 
        image_df = image_df,
        predictor_dir = predictor_dir, 
        class_landsat_dir = class_landsat_dir, 
        base_landsat_dir = base_landsat_dir, 
        site_name = site_name, 
        force = force,
        paral = FALSE,
        mod7 = mod7, mod5 = mod5, mod8 = mod8
      )}
    )
    
    return(invisible(summarise_classifications(lss)))
    
  }
  
  # --- 1. PARALLEL SETUP ---
  # Classification is CPU- and memory-bound: at most as many workers as cores. The plan is set for
  # this call (a running plan with more workers, e.g. from the downloads, is not reused) and the
  # previous plan is restored at the end.
  workers <- cpu_workers(workers, "classification")
  if (workers > 1) {
    # One OpenMP thread per worker and no OpenMP thread binding (see omp_single_thread_env()); set
    # before the workers start, as they inherit it
    old_env <- omp_single_thread_env()
    on.exit(restore_env(old_env), add = TRUE)
  }
  restore_plan <- use_workers(workers)
  on.exit(restore_plan(), add = TRUE)
  # --- END OF SETUP ---
  
  # Apply the classifying function to each image file in parallel
  lss <- future.apply::future_lapply(image_df$file, function(f) {
    safe_classify(
      imageid = f, 
      image_df = image_df,
      predictor_dir = predictor_dir, 
      class_landsat_dir = class_landsat_dir, 
      base_landsat_dir = base_landsat_dir, 
      site_name = site_name, 
      force = force,
      paral = TRUE,
      mod7 = mod7, mod5 = mod5, mod8 = mod8
    )},
    future.packages = c("dplyr", "sf", "terra", "lubridate", model_packages(mod5, mod7, mod8)),
    future.seed = TRUE,
    future.scheduling = 10
  )
  
  return(invisible(summarise_classifications(lss)))
}

# Internal wrapper: an error in one image does not stop the whole run.
# Returns list(file, ok, msg).
safe_classify <- function(imageid, ...) {
  tryCatch({
    out <- classifying_function(imageid = imageid, ...)
    list(file = imageid, ok = !is.null(out), msg = NA_character_)
  }, error = function(e) {
    list(file = imageid, ok = FALSE, msg = conditionMessage(e))
  })
}

# Internal: collect results, warn about failed images, return classified ids
summarise_classifications <- function(lss) {
  failed <- Filter(function(x) !x$ok && !is.na(x$msg), lss)
  if (length(failed) > 0) {
    msgs <- vapply(failed, function(x) paste0(x$file, ": ", x$msg), character(1))
    warning(length(failed), " image(s) could not be classified:\n",
            paste(utils::head(msgs, 20), collapse = "\n"),
            if (length(msgs) > 20) "\n..." else "",
            call. = FALSE)
  }
  ok <- vapply(lss, function(x) isTRUE(x$ok), logical(1))
  message(sum(ok), " of ", length(lss), " image(s) classified (or already classified)")
  # returned invisibly: printing hundreds of file names to the console helps nobody
  invisible(unlist(lapply(lss[ok], `[[`, "file")))
}

# Internal Function to Classify a Single Landsat Image
classifying_function <- function(imageid, image_df, predictor_dir, class_landsat_dir,
                                 base_landsat_dir, site_name, force = FALSE,
                                 mod8, mod7, mod5, paral = TRUE) {
  # imageid <- image_df$file[[1]]
  # Check if the classified raster already exists
  if (!file.exists(paste0(class_landsat_dir, "/", imageid)) | force == TRUE) {
    
    # When distribute images across several cores, 
    # turn internal parallelization off
    if(paral){
      terra::terraOptions(threads = 1) 
      options(rf.cores = 1, mc.cores = 1)
    }
    
    # Get the satellite ID from the image metadata
    satid <- image_df %>% dplyr::filter(file == imageid) %>% dplyr::pull(satid)
    
    # Select the appropriate model variables based on the satellite ID
    mod <- if (satid %in% c("LT05", "LT04")) mod5 else if (satid == "LE07") mod7 else mod8
    mod_vars <- mod$vars
    
    # Read the Landsat image raster
    r <- terra::rast(paste0(base_landsat_dir, "/", site_name, "/imagery/", imageid))
    
    r <- landsat_bands(r, satid, b1 = 0)
    
    # Mask pixels with QA value of 0
    r[r[["QA"]] == 0] <- NA

    # Only the predictors the model uses are calculated (each layer below is skipped otherwise)
    uses <- function(pattern) any(grepl(pattern, mod_vars, fixed = TRUE))

    # Add predictor rasters to the raster stack if they are used in the model
    if ("esalc" %in% mod_vars) {
      r[["esalc"]] <- terra::rast(paste0(predictor_dir, "/ESALC.tif"))
    }
    if ("esaw" %in% mod_vars) {
      r[["esaw"]] <- terra::rast(paste0(predictor_dir, "/ESAW.tif"))
    }
    if ("slope" %in% mod_vars) {
      r[["slope"]] <- terra::rast(paste0(predictor_dir, "/slope.tif")) / 100
    }

    # Check if the number of non-NA pixels is greater than 100
    if (sum(!is.na(terra::values(r[[1]]))) > 100) {
      # Calculate hillshade if it is used in the model
      if ("hillshade" %in% mod_vars) {
        dem <- terra::rast(dem_path(predictor_dir))
        cen <- st_coordinates(st_transform(st_centroid(st_as_sfc(st_bbox(dem))), 4326))
        sun <- landsat_sun(imageid, lon = cen[1, "X"], lat = cen[1, "Y"])
        hill <- shade(terra::terrain(dem, "slope", unit = "radians"),
                      terra::terrain(dem, "aspect", unit = "radians"), sun$elev, sun$az)
        esaw <- terra::rast(paste0(predictor_dir, "/ESAW.tif"))
        hill[esaw > 0.2] <- median(terra::values(hill, mat = FALSE), na.rm = TRUE)
        hill <- fill_missing(hill)

        r[["hillshade"]] <- hill
      }

      # Median Landsat differences, if used in the model
      extra <- list()
      if (uses("mr_diff")) {
        idate <- as.character(lubridate::ymd(stringr::str_split(imageid, "_")[[1]][4]))
        mo <- lubridate::month(idate)
        # Use the median image of the same month, or of the nearest available
        # month (circular distance, so December is next to January)
        mr_files <- list.files(predictor_dir, pattern = "^medianlandsat_[0-9]+\\.tif$")
        if (length(mr_files) == 0) {
          stop("No medianlandsat_*.tif files found. Run calc_predictors() first.")
        }
        avail_mo <- as.numeric(gsub("medianlandsat_|\\.tif", "", mr_files))
        mo_dist <- pmin(abs(avail_mo - mo), 12 - abs(avail_mo - mo))
        mo_use <- avail_mo[which.min(mo_dist)]
        mr <- terra::rast(paste0(predictor_dir, "/medianlandsat_", mo_use, ".tif"))

        # Median image minus the image, for the band pairs the model was trained with (see median_pairs()).
        # Only the differences the model uses (directly) are calculated.
        img_layers <- median_pairs(satid, mod)
        md_names <- paste0("mr_diff_", c("B1", "B2", "B3", "B4", "B5", "B6", "B7"))
        # The surface temperature of Collection 2 is missing wherever its emissivity source (ASTER GED) has no
        # data: the same blocks of pixels in every scene, up to ~10 % of a site. The Landsat 4-7 models use it
        # (above), so those pixels had no class in any TM / ETM+ scene. The gaps are filled from the
        # surroundings; an image without any temperature gets 0, the value of a missing temperature in the
        # training data.
        if ("B10" %in% img_layers[md_names %in% mod_vars]) {
          r[["B10"]] <- fill_from_near(r[["B10"]], !is.na(r[["B5"]]), none = 0)
        }
        for (k in which(md_names %in% mod_vars)) {
          x <- mr[[k]] - r[[img_layers[k]]]
          names(x) <- md_names[k]
          extra[[md_names[k]]] <- x
        }
        if (uses("mr_diff_B5_std5")) {
          x <- terra::focal(r[["B5"]], w = 5, fun = "sd") - terra::focal(mr[["B5"]], w = 5, fun = "sd")
          names(x) <- "mr_diff_B5_std5"
          extra[["mr_diff_B5_std5"]] <- x
        }
        if (uses("mr_diff_B7_std5")) {
          x <- terra::focal(r[["B7"]], w = 5, fun = "sd") - terra::focal(mr[["B7"]], w = 5, fun = "sd")
          names(x) <- "mr_diff_B7_std5"
          extra[["mr_diff_B7_std5"]] <- x
        }
      }

      # Median indices, if used in the model
      mi_names <- intersect(c("ndvi", "ndsi", "kbri", "swm", "bitm"), mod_vars)
      if (length(mi_names)) {
        mi <- terra::rast(paste0(predictor_dir, "/medianindices.tif"))
        extra[["mi"]] <- mi[[mi_names]]
      }

      # Focal statistics, if used in the model (directly, or in a pair such as B5_min5_B7_min5)
      filter <- matrix(1, nrow = 5, ncol = 5)
      filter[ceiling(length(filter) / 2)] <- 0
      vars_no_md <- gsub("mr_diff_B[57]_std5", "", mod_vars)   # (mr_diff_B5_std5 is not B5_std5)
      in_vars <- function(nm) any(grepl(paste0("(^|_)", nm, "(_|$)"), vars_no_md))
      for (b in c("B2", "B5", "B7")) {
        if (in_vars(paste0(b, "_tpi"))) {
          r[[paste0(b, "_tpi")]] <- r[[b]] - terra::focal(r[[b]], w = filter, fun = mean,
                                                          na.policy = "omit", na.rm = TRUE)
        }
      }
      for (st in c("min", "max", "sd")) {
        for (b in c("B2", "B5", "B7")) {
          nm <- paste0(b, "_", if (st == "sd") "std" else st, "5")
          if (in_vars(nm)) {
            r[[nm]] <- terra::focal(r[[b]], w = 5, fun = st, na.policy = "omit", na.rm = TRUE)
          }
        }
      }

      # Proportions of QA classes in the surroundings, if used in the model. The QA bits are read with
      # vectorised bit operations (the same values as the earlier per-pixel intToBits(), which took
      # ~1 s per layer and scene; pixels without data count as 0), and the cloud bit only once for the
      # 5- and 25-pixel proportions.
      probs_used <- intersect(c(paste0(c("cirrus", "cloud", "cshadow", "snow", "clear", "water"), "_probs5"),
                                "cloud_probs25"), mod_vars)
      if (length(probs_used)) {
        qa_vals <- as.integer(terra::values(r[["QA"]], mat = FALSE))
        qa_bit <- function(bit) {
          b <- bitwAnd(bitwShiftR(qa_vals, bit - 1L), 1L)
          b[is.na(b)] <- 0L
          x <- r[[1]]
          terra::values(x) <- b
          x
        }
        fm5 <- terra::focalMat(terra::rast(ncols = 180, nrows = 180, xmin = 0), 5, "circle")
        fm5[fm5 > 0] <- 1
        qa_bits <- c(cirrus = 3L, cloud = 4L, cshadow = 5L, snow = 6L, clear = 7L, water = 8L)
        cloud_bit <- NULL
        for (k in names(qa_bits)) {
          nm <- paste0(k, "_probs5")
          if (nm %in% mod_vars) {
            x <- qa_bit(qa_bits[[k]])
            if (k == "cloud") cloud_bit <- x
            r[[nm]] <- terra::focal(x, w = fm5, fun = "mean", na.policy = "omit", na.rm = TRUE)
          }
        }
        if ("cloud_probs25" %in% mod_vars) {
          fm25 <- terra::focalMat(terra::rast(ncols = 180, nrows = 180, xmin = 0), 25, "circle")
          fm25[fm25 > 0] <- 1
          if (is.null(cloud_bit)) cloud_bit <- qa_bit(qa_bits[["cloud"]])
          r[["cloud_probs25"]] <- terra::focal(cloud_bit, w = fm25, fun = "mean", na.policy = "omit", na.rm = TRUE)
        }
        rm(qa_vals, cloud_bit)
      }

      # Combine all rasters into a single raster stack
      if (length(extra)) r <- c(r, terra::rast(unname(extra)))
      r[["QA"]][is.na(r[["B1"]])] <- NA
      r[["QA"]][is.na(r[["B2"]])] <- NA
      r[["QA"]][is.na(r[["B3"]])] <- NA
      r[["QA"]][is.na(r[["B4"]])] <- NA
      r[["QA"]][is.na(r[["B5"]])] <- NA
      r[["QA"]][is.na(r[["B6"]])] <- NA
      r[["QA"]][is.na(r[["B7"]])] <- NA

      # The pixel table: QA, the bands and the calculated predictors only
      keep <- intersect(names(r), unique(c("QA", paste0("B", 1:7), mod_vars, pair_layers_landsat)))
      d <- as.data.frame(r[[keep]], na.rm = FALSE, cells = TRUE)
      d <- d[!is.na(d$QA), , drop = FALSE]
      for (v in grep("tpi$", names(d), value = TRUE)) d[[v]][is.na(d[[v]])] <- 0

      if(nrow(d) == 0){

        rr <- r[["QA"]]
        rr[["class"]] <- NA
        rr[["land"]] <- NA
        rr[["water"]] <- NA
        rr[["snow"]] <- NA
        rr[["cloud"]] <- NA
        rr[["artif"]] <- NA

        rr <- rr[[-1]]
        # plot(rr)
        terra::writeRaster(rr, paste0(class_landsat_dir, "/", imageid),
                           datatype = "INT1U", overwrite = T)

        return(imageid)

      } else {
        # Normalised differences: only the pairs the model uses. The pairs are named in the order of
        # pair_layers_landsat (the order the models were trained with), e.g. B5_B7, B5_min5_B7_min5.
        pr <- landsat_pairs(names(d))
        pr <- pr[pr$name %in% mod_vars, , drop = FALSE]
        for (k in seq_len(nrow(pr))) {
          d[[pr$name[k]]] <- (d[[pr$a[k]]] - d[[pr$b[k]]]) / (d[[pr$a[k]]] + d[[pr$b[k]]])
        }

        # NaN -> 0 and missing sd -> 0 (in the model's predictors), as in the training data
        for (v in intersect(mod_vars, names(d))) {
          if (is.numeric(d[[v]])) {
            d[[v]][is.nan(d[[v]])] <- 0
            if (grepl("_std", v)) d[[v]][is.na(d[[v]])] <- 0
          }
        }

        # PREDICTIONS
        # (random forest or LightGBM models: see s2_model(); predicted with s2_predict_probs())
        mod <- s2_model_load(mod, threads = if (paral) 1 else NULL)
        if (paral) release_core_binding()
        
        # Predict only pixels where all model predictors are available.
        # Pixels with any missing predictor are left NA in the output instead
        # of stopping the whole classification.
        pred_vars <- base::intersect(mod$vars, names(d))
        missing_vars <- setdiff(mod$vars, names(d))
        if (length(missing_vars) > 0) {
          stop("Predictors missing from the data: ", paste(missing_vars, collapse = ", "))
        }
        ok_rows <- stats::complete.cases(d[, pred_vars, drop = FALSE])
        d <- d[ok_rows, , drop = FALSE]
        
        out_names <- c("class", "land", "water", "snow", "cloud", "artif")
        vals <- matrix(NA_real_, nrow = terra::ncell(r), ncol = length(out_names))
        
        if (nrow(d) > 0) {
          prob <- s2_predict_probs(mod, d)
          if (nrow(prob) != nrow(d)) {
            stop("The number of predictions does not match the number of predicted pixels.")
          }
          # columns by class label (1 land, 2 water, 3 snow, 4 cloud, 5 artif); 0 for classes the
          # model does not have
          vals[d$cell, 1] <- as.numeric(colnames(prob)[max.col(prob, ties.method = "first")])
          vals[d$cell, 2:6] <- 0
          lab_col <- c("1" = 2, "2" = 3, "3" = 4, "4" = 5, "5" = 6)
          for (lab in base::intersect(colnames(prob), names(lab_col))) {
            vals[d$cell, lab_col[[lab]]] <- round(prob[, lab] * 100)
          }
        }
        rm(d)
        
        rr <- terra::rast(r[["QA"]], nlyrs = length(out_names), names = out_names)
        terra::values(rr) <- vals
        terra::writeRaster(rr, paste0(class_landsat_dir, "/", imageid),
                           datatype = "INT1U", overwrite = TRUE)
        
        return(imageid)
      }
    } else { return(NULL) }
  } else { return(NULL) }
}

# Internal: the image layers from which the mr_diff_B1 ... mr_diff_B7 predictors are made (median band minus image
# band). A band belongs with its own median. In the training data of the Landsat 4-7 models made until
# December 2026 (the random forests of April 2025, the LightGBM models of November) the images had no B1 layer, so
# the 7 median bands were paired with the layers B2, B3, B4, B5, B6, B7 and B10 by mistake: mr_diff_B7 is the median
# B7 minus the surface temperature. Those models need the same pairs here. They are known by the split points
# of mr_diff_B7 (about -28000 instead of near 0); forests, and models without mr_diff_B7, by mr_diff_B1, which
# TM and ETM+ do not have: leave it out of the training data of new models.
median_pairs <- function(satid, mod) {
  own <- paste0("B", 1:7)
  if (satid %in% c("LC08", "LC09")) return(own)
  shifted <- "mr_diff_B1" %in% mod$vars
  if (mod$type == "lightgbm") {
    txt <- strsplit(mod$model, "\n", fixed = TRUE)[[1]]
    num <- function(key) as.numeric(unlist(strsplit(sub("^[^=]*=", "", txt[startsWith(txt, paste0(key, "="))]), " ")))
    split_b7 <- num("threshold")[num("split_feature") == match("mr_diff_B7", mod$vars, nomatch = 0) - 1]
    if (length(split_b7)) shifted <- stats::median(split_b7) < -15000
  }
  if (shifted) c(own[-1], "B10") else own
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

# Internal: the layers of the Landsat band pairs (normalised differences), in the order the models were
# trained with: a pair of layers a and b (a before b) is named "a_b"
pair_layers_landsat <- c("B1", "B2", "B3", "B4", "B5", "B6", "B7",
                         "B5_min5", "B7_min5", "B5_max5", "B7_max5", "B5_std5", "B7_std5",
                         "mr_diff_B5_std5", "mr_diff_B7_std5")
landsat_pairs <- function(nms) {
  layers <- pair_layers_landsat[pair_layers_landsat %in% nms]
  if (length(layers) < 2) return(data.frame(a = character(0), b = character(0), name = character(0)))
  cb <- utils::combn(layers, 2)
  data.frame(a = cb[1, ], b = cb[2, ], name = paste(cb[1, ], cb[2, ], sep = "_"), stringsAsFactors = FALSE)
}

# Internal helper function to calculate a mode
getmode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}

# Internal: keeps a record of which classifier models classified the images of a site: one line per run and
# model in classifications/classifier_models.csv (time, snowman version, sensor, model file, its MD5 checksum
# and date, number of images, whether existing classifications were redone). The classifications of a site
# are made over months of runs and are the input of kinos and ruska; without this record nothing in the site
# folder says which model made them. files: named vector (sensor = path of the model file); never an error.
record_classifier_models <- function(class_dir, files, n_images, force = FALSE) {
  tryCatch(suppressWarnings({
    if (!length(files)) return(invisible(NULL))
    rec <- data.frame(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                      snowman_version = as.character(utils::packageVersion("snowman")),
                      sensor = names(files), model_file = basename(files),
                      model_md5 = unname(tools::md5sum(files)),
                      model_date = format(file.mtime(files), "%Y-%m-%d"),
                      images = as.integer(n_images), redone = isTRUE(force), stringsAsFactors = FALSE)
    f <- file.path(class_dir, "classifier_models.csv")
    new <- !file.exists(f)
    utils::write.table(rec, f, sep = ",", row.names = FALSE, col.names = new, append = !new, qmethod = "double")
  }), error = function(e) warning("The record of the classifier models could not be written: ", conditionMessage(e),
                                 call. = FALSE))
  invisible(NULL)
}
