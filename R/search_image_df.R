#' Extract image info
#'
#' This function extracts metadata from previously downloaded Landsat or Sentinel-2 imagery (the
#' sensor is recognised from the file names). It returns the scene table of the download functions
#' (`imagery/lss_final.csv` for Landsat, `imagery/s2s_final.csv` for Sentinel-2), completed with any images
#' on disk that are missing from it. Scenes whose images have been deleted since stay in the table.
#'
#' @param site_name A character string representing the name of the site.
#' @param base_landsat_dir A character string representing the base directory of the imagery (Landsat,
#' or the Sentinel-2 base directory).
#' @param workers A numeric value representing the number of workers for parallel processing. 
#' Used only for images that are missing from the scene table.
#' @return A tibble containing the metadata of the previously downloaded scenes.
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
#' @import sf terra stringr parallel tibble readr
search_image_df <- function(site_name, base_landsat_dir, workers = 1){
  
  area_landsat_dir <- paste0(base_landsat_dir,"/",site_name, "/imagery")
  
  tifs <- list.files(area_landsat_dir, pattern = "GMT.tif$")
  sens <- unique(stats::na.omit(image_sensor(tifs)))
  if (length(sens) > 1) {
    stop(area_landsat_dir, " has both Landsat and Sentinel-2 images; keep them in separate base directories.")
  }
  if (identical(sens, "sentinel2")) return(search_image_df_s2(site_name, area_landsat_dir, tifs, workers))
  
  # The scene table of extract_landsat(), completed with images on disk that are missing from it. Its rows are
  # kept as they are: they hold what the file names do not tell (sun elevation, the geolocation status of
  # locate_landsat(), ...) and scenes whose images have been deleted after the classification.
  f <- file.path(area_landsat_dir, "lss_final.csv")
  lss <- if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) else NULL
  missing <- setdiff(tifs, lss$file)
  if (!length(missing)) {
    if (is.null(lss)) stop("No Landsat or Sentinel-2 images in ", area_landsat_dir, call. = FALSE)
    return(lss)
  }
  new <- parse_landsat_files(missing, site_name)
  covs <- if (Sys.info()["sysname"] == "Windows" || workers <= 1) {
    lapply(new$file, calc_coverages, image_dir = area_landsat_dir)
  } else {
    mclapply(new$file, function(f) { release_core_binding(); calc_coverages(f, image_dir = area_landsat_dir) }, mc.cores = workers)
  }
  new <- full_join(new, bind_rows(covs), by = "file")
  # columns read as text or numbers in the old table stay so
  if (!is.null(lss)) for (v in intersect(names(new), names(lss))) {
    if (is.character(lss[[v]]) && !is.character(new[[v]])) new[[v]] <- as.character(new[[v]])
    if (is.numeric(lss[[v]]) && is.character(new[[v]])) new[[v]] <- suppressWarnings(as.numeric(new[[v]]))
  }
  lss <- bind_rows(lss, new) %>% arrange(date)
  write_csv(lss, f)
  lss
}

# Internal: scene information from snowman's Landsat file names
# (<sat>_L2SP_<path><row>_<date>_<processing date>_02_<tier>_<hhmmss>GMT.tif)
parse_landsat_files <- function(files, site_name) {
  p <- strsplit(basename(files), "_")
  g <- function(i) vapply(p, function(z) if (length(z) >= i) z[i] else NA_character_, character(1))
  tibble(area = site_name, file = files, collection = gsub("0", "C", g(6)), tier = g(7), satid = g(1),
         path = as.numeric(substr(g(3), 1, 3)), row = as.numeric(substr(g(3), 4, 6)), date = ymd(g(4)),
         time = gsub(".tif", "", g(8), fixed = TRUE))
}

# Internal: the Sentinel-2 scene table: s2s_final.csv, completed with images missing from it
search_image_df_s2 <- function(site_name, image_dir, tifs, workers = 1) {
  f <- file.path(image_dir, "s2s_final.csv")
  s2s <- if (file.exists(f)) readr::read_csv(f, show_col_types = FALSE) else NULL
  missing <- setdiff(tifs, s2s$file)
  if (!length(missing)) return(s2s)
  new <- parse_s2_files(tibble(file = missing), site_name)
  covs <- if (Sys.info()["sysname"] == "Windows" || workers <= 1) {
    lapply(new$file, calc_coverages_s2, image_dir = image_dir)
  } else {
    mclapply(new$file, function(f) { release_core_binding(); calc_coverages_s2(f, image_dir = image_dir) }, mc.cores = workers)
  }
  new <- full_join(new, bind_rows(covs), by = "file")
  s2s <- bind_rows(s2s, new) %>% arrange(date)
  write_csv(s2s, f)
  s2s
}
