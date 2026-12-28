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
