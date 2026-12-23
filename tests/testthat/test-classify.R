test_that("snow and vegetation are told apart, also where the surface temperature is missing", {
  skip_if_not_installed("lightgbm")
  s <- fake_site()
  suppressMessages(classify_landsat(s$table, s$site, s$base))
  for (f in s$files) {
    v <- terra::values(terra::rast(file.path(s$base, s$site, "classifications", f)))
    expect_equal(colnames(v), c("class", "land", "water", "snow", "cloud", "artif"))
    expect_false(anyNA(v[, "class"]))
    snow <- rep(1:30, each = 30) <= 15
    expect_gt(mean(v[snow, "class"] == 3), 0.9)
    expect_gt(mean(v[!snow, "class"] == 1), 0.9)
    expect_true(all(abs(rowSums(v[, -1]) - 100) <= 3))
  }
})
