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
  read <- process_feature                                              # the same function, but for the archive's address
  expect_match(deparse(body(read)[[2]])[1], "make_vsicurl_url")
  body(read)[[2]] <- quote(make_vsicurl_url <- function(base_url) base_url)
  area <- c(5e5 + 600, 5e5 + 1800, 7.6e6 + 600, 7.6e6 + 1500)          # 30 rows x 40 columns
  aoi <- sf::st_as_sf(sf::st_as_sfc(sf::st_bbox(c(xmin = area[1], ymin = area[3], xmax = area[2], ymax = area[4]),
                                                crs = sf::st_crs(32634))))
  get <- function(offset) {
    out <- tempfile("out"); dir.create(out)
    x <- read(item, out, aoi, area, 30, offset = offset)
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
  expect_equal(n$res$status, "ERROR"); expect_match(n$res$message, "do not overlap"); expect_lt(t[["elapsed"]], 4)
})
