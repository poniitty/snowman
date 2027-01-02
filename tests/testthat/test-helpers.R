test_that("quality flags are read as the bits of the value", {
  q <- c(NA, 1, 21824, 22280, 13600, 5440, 7698)
  for (b in 0:7) {
    ref <- vapply(q, function(x) if (is.na(x)) 0 else as.numeric(intToBits(as.integer(x))[b + 1]), 0)
    expect_equal(as.numeric(qa_pixel_bit(q, b)), ref)
  }
})

test_that("missing cells are filled; a layer without data does not hang", {
  r <- terra::rast(nrows = 40, ncols = 40, nlyrs = 2); names(r) <- c("a", "b")
  v <- cbind(rep(5, 1600), NA); v[1:700, 1] <- NA
  terra::values(r) <- v
  x <- fill_missing(r)
  expect_equal(names(x), c("a", "b"))
  expect_equal(range(terra::values(x[["a"]])), c(5, 5))
  expect_equal(range(terra::values(x[["b"]])), c(0, 0))
  # from the surroundings, inside `where` only
  y <- terra::init(r[[1]], "x"); full <- y; gap <- terra::init(y, "col") %in% 15:20
  y <- terra::ifel(gap, NA, y); where <- terra::init(y, "row") > 5
  z <- fill_from_near(y, where)
  i <- terra::values(gap & where)[, 1] == 1
  expect_lt(max(abs(terra::values(z)[i] - terra::values(full)[i])), 4 * terra::res(y)[1])
  expect_true(all(is.na(terra::values(z)[terra::values(gap & !where)[, 1] == 1])))
})

test_that("the sun position is right, also where the overpass falls on the previous UTC day", {
  # solar noon at the June solstice (24.94 E: 12:00 - 99.8 min, equation of time -1.8 min): due south, at
  # 90 - (latitude - 23.44) degrees
  s <- sun_position(as.POSIXct("2020-06-21 10:22:02", tz = "UTC"), 24.94, 60.17)
  expect_lt(abs(s$elev - (90 - 60.17 + 23.44)), 0.05); expect_lt(abs(s$az - 180), 0.3)
  # morning overpass over New Zealand: the sun is in the north-east
  s <- landsat_sun("LC08_L2SP_073089_20200114_20200823_02_T1_220900GMT.tif", 172.5, -42)
  expect_gt(s$az, 30); expect_lt(s$az, 90); expect_gt(s$elev, 40)
})

test_that("areas in degrees are measured in the site's projection, without s2 and lwgeom", {
  old <- sf::sf_use_s2()
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  suppressMessages(sf::sf_use_s2(FALSE))
  square <- function(x0) sf::st_as_sfc(sf::st_bbox(c(xmin = x0, ymin = 7.66e6, xmax = x0 + 2e4, ymax = 7.68e6), crs = 32634))
  x <- sf::st_sf(id = 1:2, geometry = c(square(5e5), square(5.5e5)))
  expect_equal(area_m2(sf::st_transform(x, 4326), 32634), c(4e8, 4e8), tolerance = 1e-4)
})

test_that("workers may use all cores of the job, also when the session is bound to one", {
  skip_on_os(c("windows", "mac", "solaris")); skip_on_cran()
  own <- parallel::mcaffinity(); skip_if(length(own) < 2)
  env <- Sys.getenv(c("OMP_PROC_BIND", "OMP_NUM_THREADS"), unset = NA); old <- future::plan()
  on.exit({ parallel::mcaffinity(own); restore_env(env); future::plan(old) })
  parallel::mcaffinity(own[1]); Sys.setenv(OMP_PROC_BIND = "true"); Sys.unsetenv("OMP_NUM_THREADS")
  start_worker_plan(2)
  w <- future.apply::future_lapply(1:2, function(i) list(length(parallel::mcaffinity()), Sys.getenv("OMP_PROC_BIND"), Sys.getenv("OMP_NUM_THREADS")))
  for (x in w) { expect_gt(x[[1]], 1); expect_equal(x[[2]], "false"); expect_equal(x[[3]], "1") }
  # the session itself is as it was
  expect_equal(parallel::mcaffinity(), own[1]); expect_equal(Sys.getenv("OMP_PROC_BIND"), "true"); expect_equal(Sys.getenv("OMP_NUM_THREADS"), "")
})
