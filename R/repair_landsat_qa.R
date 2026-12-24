#' Find and Repair Landsat Images with Averaged Quality Flags
#'
#' Where a site lies in two WRS rows of a path, the rows of an acquisition are mosaicked. Up to version
#' 0.2.0 the quality layers (`QA_PIXEL`, `QA_RADSAT`) were averaged like the reflectances. They are bit
#' fields, so where the rows' values differed (a quarter to a third of the overlap in some scenes, and all pixels
#' that only one of the rows covers) the average holds meaningless flags: "clear" averaged with "no data"
#' reads as snow and water, and other combinations as fill. The reflectances are not affected.
#'
#' The function reads the `QA_PIXEL` layer of every image that is on disk and counts the values that
#' Landsat Collection 2 never holds (a flag that disagrees with its confidence bits, or a reserved
#' confidence). With `repair = TRUE` the rows of the affected acquisitions are downloaded again and mosaicked
#' with the flags of the first row that has data; the image keeps its name, place and (for scenes moved by
#' [locate_landsat()]) offset, and its classification is deleted. Then run [classify_landsat()] again, which
#' classifies the repaired images only, and rebuild what was made from them (ruska's `build_cube()` notices the
#' changed files).
#'
#' @param site_name,base_landsat_dir As in [extract_landsat()].
#' @param repair Download the affected acquisitions again (otherwise they are only listed).
#' @param min_share Smallest share of impossible values (of the pixels with data) for an image to count as
#'   affected.
#' @param workers Parallel R processes for reading the images.
#' @return A data frame with one row per affected image: `file`, `share` (impossible `QA_PIXEL` values) and,
#'   with `repair = TRUE`, `repaired`; invisibly.
#' @examples
#' \dontrun{
#' repair_landsat_qa("Kilpisjarvi", "/data/landsat", repair = FALSE)   # which images are affected?
#' repair_landsat_qa("Kilpisjarvi", "/data/landsat")
#' image_df <- search_image_df("Kilpisjarvi", "/data/landsat")
#' classify_landsat(image_df, site_name = "Kilpisjarvi", base_landsat_dir = "/data/landsat", workers = 4)
#' }
#' @export
repair_landsat_qa <- function(site_name, base_landsat_dir, repair = TRUE, min_share = 0.001, workers = 1) {
  img_dir <- file.path(base_landsat_dir, site_name, "imagery")
  files <- list.files(img_dir, pattern = "^L[A-Z][0-9]{2}_L2.*GMT\\.tif$")
  if (!length(files)) stop("No Landsat images in ", img_dir, call. = FALSE)
  share <- if (workers > 1 && .Platform$OS.type == "unix") {
    unlist(parallel::mclapply(file.path(img_dir, files), qa_invalid_share, mc.cores = workers))
  } else vapply(file.path(img_dir, files), qa_invalid_share, numeric(1), USE.NAMES = FALSE)
  hit <- which(is.finite(share) & share >= min_share)
  out <- data.frame(file = files[hit], share = round(share[hit], 4))
  message(length(hit), " of ", length(files), " Landsat image(s) have averaged quality flags")
  if (!nrow(out)) return(invisible(out))
  out <- out[order(-out$share), ]
  rownames(out) <- NULL
  if (!repair) return(invisible(out))
  tmpl <- terra::rast(file.path(img_dir, files[1]))
  ff <- file.path(img_dir, "lss_final.csv")
  lss <- if (file.exists(ff)) readr::read_csv(ff, show_col_types = FALSE) else NULL
  offset <- function(f, v) {
    x <- if (is.null(lss) || !v %in% names(lss)) NA else lss[[v]][match(f, lss$file)]
    if (is.na(x)) 0L else as.integer(x)
  }
  out$repaired <- FALSE
  for (i in seq_len(nrow(out))) {
    f <- out$file[i]
    ok <- try(relocate_scene(f, offset(f, "geo_dx"), offset(f, "geo_dy"), img_dir, tmpl), silent = TRUE)
    if (inherits(ok, "try-error")) {
      message("  could not download ", f, " again: ", trimws(as.character(ok)))
    } else out$repaired[i] <- qa_invalid_share(file.path(img_dir, f)) < min_share
  }
  message(sum(out$repaired), " image(s) repaired; run classify_landsat() again")
  invisible(out)
}

# Internal: share of the pixels with data whose QA_PIXEL value cannot occur (NA: the layer cannot be read)
qa_invalid_share <- function(file) {
  tryCatch({
    r <- terra::rast(file)
    i <- grep("^qa_pixel$", names(r), ignore.case = TRUE)
    if (!length(i)) return(NA_real_)
    q <- terra::values(r[[i[1]]], mat = FALSE)
    data <- is.finite(q) & q != 1
    if (!any(data)) return(0)
    mean(qa_pixel_invalid(q[data]))
  }, error = function(e) NA_real_)
}
