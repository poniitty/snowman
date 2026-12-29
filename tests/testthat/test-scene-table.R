test_that("the scene table keeps its columns and rows when images come and go", {
  s <- fake_site()
  tab <- suppressWarnings(search_image_df(s$site, s$base))
  expect_setequal(tab$file, s$files)
  expect_equal(tab$path, c(196, 196)); expect_equal(sort(tab$satid), c("LC08", "LT05"))
  f <- file.path(s$img, "lss_final.csv")
  tab$SUN_ELEVATION <- c(35.5, 41.2); tab$geo_status <- "in place"
  readr::write_csv(tab, f)
  # a new image on disk is added, a deleted image stays in the table
  new <- "LC09_L2SP_196011_20230520_20230522_02_T1_100830GMT.tif"
  fake_image(s$img, new); file.remove(file.path(s$img, s$files[2]))
  t2 <- search_image_df(s$site, s$base)
  expect_setequal(t2$file, c(s$files, new))
  expect_equal(t2$SUN_ELEVATION[match(tab$file, t2$file)], tab$SUN_ELEVATION)
  expect_equal(t2$geo_status[match(tab$file, t2$file)], tab$geo_status)
  expect_equal(t2$clear_proportion[t2$file == new], 1)
  expect_equal(nrow(search_image_df(s$site, s$base)), 3)
})

test_that("images that were moved or corrected are not completed with new rows", {
  s <- fake_site()
  f <- sprintf("LT05_L2SP_196011_1990%s_20200912_02_T2_093000GMT.tif", c("0501", "0517", "0602", "0618", "0704", "0720"))
  file.copy(file.path(s$img, s$files[2]), file.path(s$img, f))
  d <- data.frame(file = f, fill_proportion = c(0.3, 0, 0.3, 0.3, 0.3, 0.3), geo_status = c("in place", "in place", "relocated", rep("in place", 3)),
                  geo_dx = c(0, 0, 30, 1, 0, NA), geo_dy = c(0, 0, 8, 0, 0, NA), geo_terrain = c(NA, NA, FALSE, FALSE, TRUE, FALSE))
  file.remove(file.path(s$img, s$files))
  write.csv(d, file.path(s$img, "lss_final.csv"), row.names = FALSE)
  closed <- function() closed_acquisitions(s$img, "lss_final.csv", "lss_rejected.csv", acq_of = function(x) substr(basename(x), 18, 25))
  # open: partial and untouched; closed: complete, relocated, moved by a pixel, terrain correction added
  expect_setequal(closed(), c("19900517", "19900602", "19900618", "19900704"))
  # set aside for its place: not downloaded again
  file.remove(file.path(s$img, f[1]))
  write.csv(data.frame(file = f[1], fill_proportion = 0.3, cloud_proportion = 0.2, reason = "geolocation"),
            file.path(s$img, "lss_rejected.csv"), row.names = FALSE)
  expect_true("19900501" %in% closed())
})
