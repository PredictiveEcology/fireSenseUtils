## powerOf10Scale(): the one scale rule of every continuous covariate and the year climate.

test_that("powerOf10Scale is the largest power of 10 not above the largest absolute value", {
  expect_identical(powerOf10Scale(c(12, 350, 80)), 100)
  expect_identical(powerOf10Scale(350), 100)
  expect_identical(powerOf10Scale(100), 100)      # a power of 10 is its own scale
  expect_identical(powerOf10Scale(999), 100)      # floor, not ceiling
  expect_identical(powerOf10Scale(4.2), 1)
  expect_equal(powerOf10Scale(0.3), 0.1)
  expect_identical(powerOf10Scale(c(5, 28)), 10)
})

test_that("powerOf10Scale takes the maximum over the absolute values", {
  expect_identical(powerOf10Scale(c(-2500, 10)), 1000)
  expect_identical(powerOf10Scale(-350), 100)
})

test_that("powerOf10Scale gives 1 when there is no magnitude, and ignores NA and non-finite values", {
  expect_identical(powerOf10Scale(0), 1)
  expect_identical(powerOf10Scale(c(0, 0, 0)), 1)
  expect_identical(powerOf10Scale(numeric(0)), 1)
  expect_identical(powerOf10Scale(c(NA, NaN, Inf, -Inf)), 1)
  expect_identical(powerOf10Scale(c(0, NA, 350, Inf)), 100)
})

test_that("a climate variable that no table knows is scaled by its data, the same as the ignition data", {
  ## the ignition rescaler is this rule on the column maximum (test-prepareIgnitionData.R); here the same numbers
  expect_equal(c(150, 320, 90) / powerOf10Scale(c(150, 320, 90)), c(1.5, 3.2, 0.9))
})

test_that("standardiseYearClimate centres on the fit-years mean and scales by the power of 10 of the yearly means", {
  x <- c(a = 120, b = 180, c = 240)
  expect_equal(standardiseYearClimate(x), (x - 180) / 100)
  expect_equal(standardiseYearClimate(x, center = 100, scale = 50), (x - 100) / 50)  # given, as the stored fit has it
  expect_equal(standardiseYearClimate(c(a = 3, b = 3)), c(a = 0, b = 0))              # years that do not differ
  ## the scale does not move when a year is added, unlike an sd
  expect_equal(unname(standardiseYearClimate(c(x, d = 300))[c("a", "b")]), (c(120, 180) - 210) / 100)
})
