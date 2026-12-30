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
#' Where there is no land cover at all (ESA WorldCover leaves out Antarctica), a model that needs it is replaced by
#' `latest_<sensor>_no_landcover.rds`.
#' @param workers Number of images classified in parallel; at most the cores available to the R
#' session (`parallelly::availableCores()`) are used.
#' @param force Logical, if TRUE classification will be run also for images with previously classified.
#' @param max_failed A few images that cannot be classified (e.g. damaged files) only give a warning. When more
#' than this share of the images fail (default 5 %, and more than 5 images), or all of them, the function stops with
#' an error, after the others have been classified. 1: never.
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
#' @import rstac sf terra stringr parallel tibble
classify_landsat <- function(image_df, site_name, base_landsat_dir, model_dir = NULL, workers = 1, force = FALSE,
                             max_failed = 0.05) {
  # Define directories for predictors and classifications
  predictor_dir <- paste0(base_landsat_dir, "/", site_name, "/predictors")
  class_landsat_dir <- paste0(base_landsat_dir, "/", site_name, "/classifications")
  
  # Create the classifications directory if it does not exist
  if (!dir.exists(class_landsat_dir)) {
    dir.create(class_landsat_dir)
  }
  
  # the model of a sensor; at a site without land cover the one fitted without it
  model_file <- local({ known <- list(); function(s) {
    if (is.null(known[[s]])) known[[s]] <<- site_model_file(s, predictor_dir, model_dir)
    known[[s]]
  } })
  tifs <- list.files(class_landsat_dir, pattern = ".tif$")
  
  if(!force){
    sensors <- intersect(c("TM05", "LE07", "LC08"), unique(landsat_sensor(unique(image_df$satid))))
    warn_other_models(class_landsat_dir, vapply(sensors, model_file, ""))
    image_df <- image_df %>% 
      dplyr::filter(!file %in% tifs)
  }
  
  image_df <- present_scenes(image_df, file.path(base_landsat_dir, site_name, "imagery"), "classifying")
  if(nrow(image_df) == 0 & !force){
    message("All imagery classified previously!")
    return(NULL)
  }
  
  
  # Load the models the images need; each is checked against the predictors that are calculated here
  load_model <- function(sensor, satids) {
    if (!any(satids %in% image_df$satid)) return(NULL)
    check_landsat_model(model_file(sensor), sensor, quiet = TRUE)
  }
  mod5 <- load_model("TM05", c("LT04", "LT05"))
  mod7 <- load_model("LE07", "LE07")
  mod8 <- load_model("LC08", c("LC08", "LC09"))
  # which models classify these images: a line per model in classifications/classifier_models.csv
  used <- c(TM05 = !is.null(mod5), LE07 = !is.null(mod7), LC08 = !is.null(mod8))
  n_img <- c(TM05 = sum(image_df$satid %in% c("LT05", "LT04")), LE07 = sum(image_df$satid %in% "LE07"),
             LC08 = sum(image_df$satid %in% c("LC08", "LC09")))
  record_classifier_models(class_landsat_dir, vapply(names(used)[used], model_file, ""),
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
    
    return(invisible(summarise_classifications(lss, max_failed)))
    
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
  
  return(invisible(summarise_classifications(lss, max_failed)))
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

# Internal: collect results, warn about failed images (stop when they are many), return classified ids
summarise_classifications <- function(lss, max_failed = 0.05) {
  ok <- vapply(lss, function(x) isTRUE(x$ok), logical(1))
  message(sum(ok), " of ", length(lss), " image(s) classified (or already classified)")
  failed <- Filter(function(x) !x$ok && !is.na(x$msg), lss)
  if (length(failed) > 0) {
    why <- vapply(failed, `[[`, character(1), "msg")
    msgs <- paste0(vapply(failed, `[[`, character(1), "file"), ": ", why)
    if (max_failed < 1 && (length(failed) == length(lss) || length(failed) > max(5, max_failed * length(lss)))) {
      stop(length(failed), " of ", length(lss), " images could not be classified. The most common reason: ",
           names(sort(table(why), decreasing = TRUE))[1], "\nThe first ones:\n", paste(utils::head(msgs, 5), collapse = "\n"),
           if (any(ok)) "\nThe other images are classified: the same call goes on with the missing ones.", call. = FALSE)
    }
    warning(length(failed), " image(s) could not be classified:\n",
            paste(utils::head(msgs, 20), collapse = "\n"),
            if (length(msgs) > 20) "\n..." else "",
            call. = FALSE)
  }
  # returned invisibly: printing hundreds of file names to the console helps nobody
  invisible(unlist(lapply(lss[ok], `[[`, "file")))
}

# Internal Function to Classify a Single Landsat Image
classifying_function <- function(imageid, image_df, predictor_dir, class_landsat_dir,
                                 base_landsat_dir, site_name, force = FALSE,
                                 mod8, mod7, mod5, paral = TRUE) {
  out_file <- paste0(class_landsat_dir, "/", imageid)
  if (file.exists(out_file) && !force) return(NULL)

  # Images are distributed across the cores: no parallel work inside one image
  if (paral) {
    terra::terraOptions(threads = 1)
    options(rf.cores = 1, mc.cores = 1)
  }

  # The model of the image's sensor
  satid <- image_df %>% dplyr::filter(file == imageid) %>% dplyr::pull(satid)
  sensor <- landsat_sensor(satid[1])
  mod <- switch(sensor, TM05 = mod5, LE07 = mod7, LC08 = mod8)

  # The predictors: the same two functions make the training data of the models
  st <- landsat_feature_stack(imageid, paste0(base_landsat_dir, "/", site_name, "/imagery"), predictor_dir,
                              vars = mod$vars, median_pairs = model_median_pairs(mod, sensor),
                              flat_slope = mod$info$flat_slope)
  if (is.null(st)) return(NULL)
  d <- as.data.frame(st, na.rm = FALSE, cells = TRUE)
  d <- d[!is.na(d$QA), , drop = FALSE]

  out_names <- c("class", "land", "water", "snow", "cloud", "artif")
  vals <- matrix(NA_real_, nrow = terra::ncell(st), ncol = length(out_names))

  if (nrow(d) > 0) {
    d <- landsat_prep_predictors(d, mod$vars)
    missing_vars <- setdiff(mod$vars, names(d))
    if (length(missing_vars) > 0) {
      stop("Predictors missing from the data: ", paste(missing_vars, collapse = ", "))
    }
    # Only pixels where all predictors are available are predicted; the others stay NA in the output. LightGBM
    # models do without the land cover class where the map has none (open sea).
    need <- if (mod$type == "lightgbm") setdiff(mod$vars, "esalc") else mod$vars
    d <- d[stats::complete.cases(d[, need, drop = FALSE]), , drop = FALSE]
  }
  if (nrow(d) > 0) {
    # (random forest or LightGBM models: see s2_model(); predicted with s2_predict_probs())
    mod <- s2_model_load(mod, threads = if (paral) 1 else NULL)
    if (paral) release_core_binding()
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

  rr <- terra::rast(st[["QA"]], nlyrs = length(out_names), names = out_names)
  terra::values(rr) <- vals
  terra::writeRaster(rr, out_file, datatype = "INT1U", overwrite = TRUE)
  imageid
}

# Internal helper function to calculate a mode
getmode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}

# Internal: a warning when images of the site were classified with other models than the ones in use now (files: named
# vector, sensor = path of the model file), as far as the record tells: two models in one time series can look like a
# change of the snow. Classifying all images again (force = TRUE) starts a new account.
warn_other_models <- function(class_dir, files) {
  f <- file.path(class_dir, "classifier_models.csv")
  if (!length(files) || !file.exists(f)) return(invisible(NULL))
  rec <- tryCatch(utils::read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (!all(c("sensor", "model_md5", "model_date", "images", "redone") %in% names(rec))) return(invisible(NULL))
  md5 <- tools::md5sum(files)
  other <- unlist(lapply(names(files), function(s) {
    r <- rec[rec$sensor == s, , drop = FALSE]
    r <- r[seq_len(nrow(r)) >= max(c(1, which(r$redone %in% TRUE))), , drop = FALSE]
    r <- r[r$model_md5 != md5[[match(s, names(files))]], , drop = FALSE]
    if (nrow(r)) paste0(sum(r$images), " of ", s, " (model of ", paste(unique(r$model_date), collapse = ", "), ")")
  }))
  if (length(other)) {
    warning("Images of this site were classified with other models than the ones in use now: ", paste(other, collapse = "; "),
            ". Classify all images with the same models (force = TRUE).", call. = FALSE)
  }
  invisible(NULL)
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
