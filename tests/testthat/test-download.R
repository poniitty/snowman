# process_feature(), the function that reads a scene from the archive, on band files on the disk

test_that("a scene is read at an offset onto the area's grid, and not tried again where it has no data", {
  d <- tempfile("bands"); dir.create(d)
  scene <- "LC08_L2SP_197011_20200620_20200824_02_T1"
  bands <- c(paste0("SR_B", 1:7), "ST_B10", "QA_PIXEL", "QA_RADSAT")
  r <- terra::rast(nrows = 80, ncols = 90, xmin = 5e5, xmax = 5e5 + 2700, ymin = 7.6e6, ymax = 7.6e6 + 2400, crs = "EPSG:32634")
  set.seed(1)
  href <- vapply(bands, function(b) {
    x <- terra::setValues(r, sample(7000:20000, terra::ncell(r))); names(x) <- paste(scene, b, sep = "_")
    f <- file.path(d, paste0(scene, "_", b, ".TIF"))
    terra::writeRaster(x, f, datatype = "INT2U"); f
  }, "")
  item <- structure(list(type = "Feature", stac_version = "1.0.0", id = "LC08_L2SP_197011_20200620_02_T1",
                         geometry = list(type = "Point", coordinates = c(21, 69)), bbox = c(21, 69, 22, 70), links = list(),
                         properties = list(created = "2020-08-24T00:00:00Z", datetime = "2020-06-20T10:12:13Z"),
                         assets = lapply(rev(href), function(f) list(href = f))),
                    class = c("doc_item", "rstac_doc", "list"))
  area <- c(5e5 + 600, 5e5 + 1800, 7.6e6 + 600, 7.6e6 + 1500)          # 30 rows x 40 columns
  aoi <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = area[1], ymin = area[3], xmax = area[2], ymax = area[4]),
                                                crs = sf::st_crs(32634))))
  get <- function(offset) {
    out <- tempfile("out"); dir.create(out)
    x <- process_feature(item, out, aoi, area, 30, offset = offset)
    list(res = x, file = file.path(out, x$file))
  }
  a <- get(c(0, 0))
  expect_equal(a$res$status, "SUCCESS")
  expect_equal(a$res$file, "LC08_L2SP_197011_20200620_20200824_02_T1_101213GMT.tif")
  y <- terra::rast(a$file)
  expect_equal(names(y), bands)
  B5 <- terra::rast(href[["SR_B5"]])
  expect_equal(as.vector(terra::values(y$SR_B5)), as.vector(terra::values(terra::crop(B5, terra::ext(area)))))
  # content that lies 7 columns east and 5 rows south of its place
  b <- terra::rast(get(c(7 * 30, -5 * 30))$file)
  expect_equal(as.vector(terra::ext(b)), as.vector(terra::ext(area)))
  there <- terra::ext(area + c(210, 210, -150, -150))
  for (v in c("SR_B5", "QA_PIXEL")) {
    expect_equal(as.vector(terra::values(b[[v]])), as.vector(terra::values(terra::crop(terra::rast(href[[v]]), there))))
  }
  t <- system.time(n <- get(c(9e4, 0)))
  expect_equal(n$res$status, "NO_OVERLAP"); expect_equal(n$res$attempts, 1L); expect_lt(t[["elapsed"]], 4)
  expect_length(list.files(dirname(n$file)), 0)
})

test_that("a scene with a damaged band is given up and says so, for Landsat and Sentinel-2; a passing fault does not matter", {
  d <- tempfile("s2"); dir.create(d); set.seed(4)
  e <- c(5e5, 5e5 + 3600, 7.6e6, 7.6e6 + 3600); res <- c(B02 = 10, B04 = 10, B11 = 20, SCL = 20)
  href <- vapply(names(res), function(b) {
    x <- terra::rast(xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4], resolution = res[[b]], crs = "EPSG:32634")
    terra::values(x) <- if (b == "SCL") sample(4:5, terra::ncell(x), TRUE) else sample(1000:9000, terra::ncell(x), TRUE)
    f <- file.path(d, paste0("T34WDC_20230410T101031_", b, ".tif"))
    terra::writeRaster(x, f, datatype = "INT2U", gdal = c("TILED=YES", "BLOCKXSIZE=128", "BLOCKYSIZE=128")); f
  }, "")
  item <- function(href) list(id = "x", properties = list(platform = "Sentinel-2A", `s2:mgrs_tile` = "34WDC", datetime = "2023-04-10T10:10:31Z", created = "2023-04-11T00:00:00Z"),
                              assets = lapply(href, function(f) list(href = f)))
  area <- c(5e5 + 1000, 5e5 + 2000, 7.6e6 + 1000, 7.6e6 + 1800)
  aoi <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = area[1], ymin = area[3], xmax = area[2], ymax = area[4]), crs = sf::st_crs(32634))))
  get <- function(href) { out <- tempfile("out"); dir.create(out); list(res = process_feature_s2(item(href), out, aoi, area, 10, band_key = names(res)), dir = out) }
  slept <- 0; local_mocked_bindings(nap = function(s) slept <<- slept + s)
  a <- get(href)
  expect_equal(a$res$status, "SUCCESS"); expect_equal(a$res$attempts, 1L)
  y <- terra::rast(file.path(a$dir, a$res$file)); expect_equal(names(y), names(res)); expect_equal(dim(y), c(80, 100, 4))
  expect_equal(as.vector(terra::values(y$B04)), as.vector(terra::values(terra::crop(terra::rast(href[["B04"]]), terra::ext(area)))))
  # the band files are read one by one where the fast way fails, with the same result
  first <- TRUE; plain <- check_vrt
  local_mocked_bindings(check_vrt = function(...) { if (first) { first <<- FALSE; stop("cannot open B04") }; plain(...) })
  b <- get(href)
  expect_equal(b$res$status, "SUCCESS"); expect_equal(b$res$attempts, 2L)
  expect_equal(terra::values(terra::rast(file.path(b$dir, b$res$file))), terra::values(y))
  # half of a band file
  x <- readBin(href[["B11"]], "raw", file.size(href[["B11"]])); half <- file.path(d, "half_B11.tif"); writeBin(x[seq_len(length(x) %/% 3)], half)
  bad <- href; bad[["B11"]] <- half
  b <- get(bad)
  expect_equal(b$res$status, "BROKEN"); expect_match(b$res$message, "^half_B11: damaged on the server")
  bad[["B11"]] <- file.path(d, "gone_B11.tif")
  b <- get(bad)
  expect_equal(b$res$status, "BROKEN"); expect_match(b$res$message, "^gone_B11: missing on the server"); expect_length(list.files(b$dir), 0)
  expect_equal(slept, 0)
  far <- e + c(1, 1, 0, 0) * 1e5
  out <- tempfile("out"); dir.create(out)
  expect_equal(process_feature_s2(item(href), out, aoi, far, 10, band_key = names(res))$status, "NO_OVERLAP")
  # Landsat: the same with one band of ten
  scene <- "LC08_L2SP_197011_20200620_20200824_02_T1"
  l <- vapply(c("SR_B4", "SR_B5", "QA_PIXEL"), function(b) { f <- file.path(d, paste0(scene, "_", b, ".TIF")); file.copy(if (b == "SR_B5") half else href[["B11"]], f); f }, "")
  it <- structure(list(type = "Feature", stac_version = "1.0.0", id = "LC08_L2SP_197011_20200620_02_T1", geometry = list(type = "Point", coordinates = c(21, 69)), bbox = c(21, 69, 22, 70),
                       links = list(), properties = list(created = "2020-08-24T00:00:00Z", datetime = "2020-06-20T10:12:13Z"), assets = lapply(l, function(f) list(href = f))), class = c("doc_item", "rstac_doc", "list"))
  x <- process_feature(it, out, aoi, area, 20)
  expect_equal(x$status, "BROKEN"); expect_match(x$message, "SR_B5: damaged on the server"); expect_equal(x$attempts, 2L); expect_length(list.files(out), 0)
  # a folder that cannot be written
  local_mocked_bindings(can_write = function(...) FALSE, write_landsat_image = function(...) stop("No space left on device"))
  l[["SR_B5"]] <- file.path(d, paste0(scene, "_SR_B7.TIF")); file.copy(href[["B11"]], l[["SR_B5"]]); it$assets <- lapply(l, function(f) list(href = f))
  expect_equal(process_feature(it, out, aoi, area, 20)$status, "DISK")
})
