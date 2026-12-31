snow_sample <- function(melt, onset, n = 260, seed = 1) {
  set.seed(seed)
  doy <- sample(60:300, n, replace = TRUE); year <- sample(1990:2020, n, replace = TRUE)
  m <- stats::rnorm(31, melt, 8)[year - 1989]; o <- stats::rnorm(31, onset, 8)[year - 1989]
  list(doy = doy, year = year, snow = doy < m | doy > o)
}
winter <- data.frame(snow = 1, prop = 100, doy = c(15, 45, 320, 350))

test_that("the typical melt-out and duration are recovered", {
  for (case in list(c(130, 285), c(165, 270))) {
    est <- vapply(1:8, function(i) {
      d <- snow_sample(case[1], case[2], seed = i)
      r <- cal_scd(list(cell = 1, nosnow_prop = ifelse(d$snow, NA, 95), snow_prop = ifelse(d$snow, 95, NA)), d$doy, d$year, winter)
      c(r$melt, r$scd)
    }, numeric(2))
    expect_lt(abs(mean(est[1, ]) - case[1]), 4)
    expect_lt(abs(mean(est[2, ]) - (case[1] + 365 - case[2])), 10)
  }
})

test_that("the fast method agrees with mgcv", {
  d <- snow_sample(150, 280)
  a <- cal_scd(list(cell = 1, nosnow_prop = ifelse(d$snow, NA, 95), snow_prop = ifelse(d$snow, 95, NA)), d$doy, d$year, winter)
  lambdas <- 10^seq(-4, 5, length.out = 60)
  b <- snow_vars_fast(1, matrix(ifelse(d$snow, 95, NA), 1), matrix(ifelse(d$snow, NA, 95), 1), d$doy, d$year, winter,
                      snow_curve_basis(d$doy), lambdas, knot_step = 0)
  expect_lt(abs(a$melt - b$melt), 3); expect_lt(abs(a$scd - b$scd), 3); expect_equal(a$scd_raw, b$scd_raw)
})

test_that("water is what was more often water than land, and not nearly always snow", {
  k <- cbind(land = c(1, 9, 5, 0, 0, 0, 2), water = c(9, 1, 5, 5, 3, 0, 4), snow = c(5, 5, 0, 200, 0, 0, 0))
  w <- classified_water(k)
  #                        lake, land, tie, nearly always ice, too few, never seen, 6 images
  expect_equal(w$water, c(1, 0, 0, 0, 0, NA, 1))
  expect_equal(w$water_share, c(0.9, 0.1, 0.5, 1, NA, NA, 4 / 6))
})
