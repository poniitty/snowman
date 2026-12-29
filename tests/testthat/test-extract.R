# extract_landsat() from the first check to the scene table. Only the search and the download are replaced: `new` images
# are written as they come from the archive.

site_with <- function(base, new, failed = NULL, ..., force = FALSE) {
  local_mocked_bindings(extract_landsat_stac = function(..., area_landsat_dir) {
    for (f in new) f$write(area_landsat_dir)
    files <- vapply(new, `[[`, "", "file")
    if (!length(files)) return(list(meta = NULL, log = NULL))
    list(meta = dplyr::tibble(id = as.character(seq_along(files)), file = files, CLOUD_COVER = 10, SUN_ELEVATION = 40,
                              DATE_ACQUIRED = as.Date(vapply(strsplit(files, "_"), `[`, "", 4), "%Y%m%d")),
         log = dplyr::bind_rows(dplyr::tibble(file = files, status = "SUCCESS", attempts = 1L, message = "", round = 0L), failed),
         rejected = NULL, not_needed = character(0))
  }, .package = "snowman")
  suppressWarnings(suppressMessages(
    extract_landsat(aoi = list(lon = 21, lat = 68.5), site_name = "fake", base_landsat_dir = base, sats = c("LT05", "LE07", "LC08"),
                    start_date = "1984-01-01", end_date = "2024-12-31", force = force, ...)))
}
image <- function(file, ..., cloud = FALSE) list(file = file, write = function(dir) {
  fake_image(dir, file, ...)
  if (cloud) {
    r <- terra::rast(file.path(dir, file)) * 1; r$QA_PIXEL <- qa_value[["cloud"]]
    terra::writeRaster(r, file.path(dir, file), datatype = "INT2U", NAflag = 0, overwrite = TRUE)
  }
})
cols <- c("file", "id", "DATE_ACQUIRED", "CLOUD_COVER", "SUN_ELEVATION", "area", "collection", "tier", "satid", "path", "row",
          "date", "time", "fill_proportion", "cloud_proportion", "clear_proportion")

test_that("the downloaded images end up in the scene table, also after an interrupted run", {
  base <- tempfile("site"); on.exit(unlink(base, recursive = TRUE)); img <- file.path(base, "fake", "imagery")
  oli <- "LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif"
  tm1 <- "LT05_L2SP_196011_19950520_20200912_02_T1_093000GMT.tif"; tm2 <- "LT05_L2SP_196012_19950520_20200912_02_T1_093024GMT.tif"
  cloudy <- "LC08_L2SP_196011_20200531_20200825_02_T1_100835GMT.tif"
  bad <- dplyr::tibble(file = "LE07_L2SP_196011_20010601_20200917_02_T1_094500GMT.tif", status = "BROKEN", attempts = 2L,
                       message = "cannot open SR_B3", round = 0L)
  x <- site_with(base, list(image(oli), image(tm1, tm = TRUE, rows = 1:20), image(tm2, tm = TRUE, rows = 16:30), image(cloudy, cloud = TRUE)),
                 failed = bad)
  expect_equal(names(x), cols)
  expect_equal(x$file, c(tm1, oli))                                   # by date; two rows of a pass are one image
  expect_equal(x$fill_proportion, c(0, 0)); expect_equal(x$clear_proportion, c(1, 1))
  expect_equal(x$satid, c("LT05", "LC08")); expect_equal(x$path, c(196, 196)); expect_equal(x$row, c(11, 11))
  expect_equal(as.Date(x$date), as.Date(c("1995-05-20", "2020-05-15"))); expect_equal(x$tier, c("T1", "T1"))
  expect_equal(x$collection, c("C2", "C2")); expect_equal(x$time, c("093000GMT", "100830GMT")); expect_equal(x$area, c("fake", "fake"))
  expect_equal(x$SUN_ELEVATION, c(40, 40))
  expect_equal(attr(x, "failed")$file, bad$file)
  expect_setequal(list.files(img, "GMT.tif$"), c(oli, tm1))
  expect_equal(readr::read_csv(file.path(img, "lss_rejected.csv"), show_col_types = FALSE)$file, cloudy)

  # nothing new: the table stays as it is
  expect_equal(as.data.frame(site_with(base, list())), as.data.frame(x), ignore_attr = TRUE)

  # a run that ended after the download, before the table was written: the next one goes on from the images on the disk
  unlink(file.path(img, "lss_final.csv"))
  y <- site_with(base, list())
  expect_equal(as.data.frame(y), as.data.frame(x), ignore_attr = TRUE)

  # one more image later: added to the table, the other rows stay
  etm <- "LE07_L2SP_196011_20010601_20200917_02_T1_094500GMT.tif"
  z <- site_with(base, list(image(etm, tm = TRUE)))
  expect_equal(z$file, c(tm1, etm, oli)); expect_equal(names(z), cols)
  expect_equal(z$SUN_ELEVATION, c(40, 40, 40))
  expect_equal(as.data.frame(search_image_df("fake", base)), as.data.frame(z), ignore_attr = TRUE)
})

test_that("with many missing scenes the function stops after it has saved the others, and goes on at the next call", {
  base <- tempfile("site"); on.exit(unlink(base, recursive = TRUE)); img <- file.path(base, "fake", "imagery")
  one <- "LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif"
  lost <- dplyr::tibble(file = sprintf("LC08_L2SP_196011_201906%02d_20200825_02_T1_100830GMT.tif", 1:8), status = "NETWORK", attempts = 3L,
                        message = "LC08_x_SR_B1: HTTP 503", round = 2L)
  expect_error(site_with(base, list(image(one)), failed = lost), "8 of 9 scenes \\(89 %\\) could not be downloaded: 8 not reached.*HTTP 503")
  expect_equal(readr::read_csv(file.path(img, "lss_final.csv"), show_col_types = FALSE)$file, one)
  log <- read.csv(file.path(img, "download_log.csv")); expect_equal(as.vector(table(log$status)), c(8, 1))
  x <- site_with(base, list(), max_failed = 1)                         # nothing new this time
  expect_equal(x$file, one)
  expect_error(site_with(tempfile("empty"), list(image(one)), failed = lost[1:5, ]), NA)          # up to five scenes are accepted
  y <- site_with(tempfile("more"), list(image(one)), failed = lost, max_failed = 1)
  expect_equal(y$file, one); expect_equal(attr(y, "failed")$message, lost$message)
})

test_that("catalogue data that a killed run left out are filled at the next call", {
  base <- tempfile("site"); on.exit(unlink(base, recursive = TRUE)); img <- file.path(base, "fake", "imagery")
  one <- "LC08_L2SP_196011_20200515_20200825_02_T1_100830GMT.tif"
  item <- list(id = "LC08_L2SP_196011_20200515_02_T1", properties = list(created = "2020-08-25T00:00:00Z", datetime = "2020-05-15T10:08:30Z",
                                                                         `eo:cloud_cover` = 12.5, `view:sun_elevation` = 38.2))
  expect_equal(as.list(item_meta(list(item, item), landsat_item_file, one)), list(id = "1", file = one, DATE_ACQUIRED = "2020-05-15",
                                                                                 CLOUD_COVER = "12.5", SUN_ELEVATION = "38.2", item = 1L))
  expect_equal(nrow(item_meta(list(), landsat_item_file, one)), 0); expect_equal(nrow(item_meta(list(item), landsat_item_file, "other")), 0)
  t <- dplyr::tibble(file = c("a", "b", "c"), SUN_ELEVATION = c("1", NA, NA), x = NA)
  m <- dplyr::tibble(file = c("c", "a", "b"), SUN_ELEVATION = c("3", "9", NA))
  expect_equal(fill_from_meta(t, m, c("SUN_ELEVATION", "none"))$SUN_ELEVATION, c("1", NA, "3")); expect_null(fill_from_meta(NULL, m, "x"))
  dir.create(img, recursive = TRUE); fake_image(img, one)              # an image of a run that was killed
  known <- item_meta(list(item), landsat_item_file, one)[, 1:5]
  local_mocked_bindings(extract_landsat_stac = function(...) list(meta = NULL, log = NULL, known = known))
  run <- function() suppressMessages(extract_landsat(aoi = list(lon = 21, lat = 68.5), site_name = "fake", base_landsat_dir = base))
  x <- run(); expect_equal(x$SUN_ELEVATION, 38.2); expect_equal(x$CLOUD_COVER, 12.5)
  f <- file.path(img, "lss_final.csv"); y <- read.csv(f); y$SUN_ELEVATION <- NA; write.csv(y, f, row.names = FALSE, na = "NA"); unlink(file.path(img, "lss.csv"))
  expect_equal(run()$SUN_ELEVATION, 38.2); expect_equal(read.csv(f)$SUN_ELEVATION, 38.2)
})

test_that("no function of the package is defined twice", {
  # a second definition silently replaces the first one, in the order of the file names
  d <- test_path("..", "..", "R")
  skip_if_not(dir.exists(d))
  nm <- unlist(lapply(list.files(d, "\\.R$", full.names = TRUE), function(f) {
    e <- parse(f, keep.source = FALSE)
    unlist(lapply(e, function(x) if (is.call(x) && identical(x[[1]], quote(`<-`)) && is.name(x[[2]])) as.character(x[[2]])))
  }))
  expect_equal(nm[duplicated(nm)], character(0))
})
