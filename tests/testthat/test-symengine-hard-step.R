test_that("a 1e30-scaled switch is constant for symengine and restored in the text", {
  skip_if_not_installed("symengine")
  .s <- rxS(
    "f <- a*exp(eta)\nr <- pe*sqrt(f^2)\ng <- ifelse(r*1e30 <= 0, 1, ifelse(r*1e30 < 1e-8*1e30, 1e-4, r))\ny <- g*f"
  )
  .d1 <- symengine::D(.s$y, "eta")
  .d3 <- symengine::D(symengine::D(.d1, "eta"), "eta")
  expect_false(grepl("Derivative(rx", as.character(.d3), fixed = TRUE))
  expect_false(grepl("Derivative(rxLt", as.character(.d3), fixed = TRUE))
  .t <- rxFromSE(.d3)
  expect_false(grepl("rx_hs_", .t, fixed = TRUE))
  expect_true(grepl("<=", .t, fixed = TRUE) || grepl("rxLeq", .t, fixed = TRUE))
  # the value keeps the guard
  .y <- .s$y
  .v <- rxFromSE(.y)
  expect_false(grepl("rx_hs_", .v, fixed = TRUE))
  expect_true(grepl("1e+30", .v, fixed = TRUE) || grepl("1e30", .v, fixed = TRUE) || grepl("1.0e+30", .v, fixed = TRUE))
})

test_that("the derivative of a guard ifelse() is taken branch by branch and keeps the guard", {
  skip_if_not_installed("symengine")
  .s <- rxS(
    "f <- a*exp(eta)\nr <- pe*sqrt(f^2)\ng <- ifelse(r*1e30 <= 0, 1, ifelse(r*1e30 < 1e-8*1e30, 1e-4, pe*exp(eta)/(1 + a*b)))"
  )
  .d <- symengine::D(.s$g, "eta")
  expect_false(grepl("Subs(Derivative(ifelse", as.character(.d), fixed = TRUE))
  .t <- rxFromSE(.d)
  expect_false(grepl("rx_h[spq]_", .t))
  expect_true(grepl("ifelse(", .t, fixed = TRUE))
  .f <- function(txt, p) {
    .e <- list2env(p)
    eval(parse(text = gsub("Rx_pow_di", "`^`", txt)), .e)
  }
  .p <- list(a = 1.3, b = 0.7, pe = 0.4, eta = 0.2)
  .h <- 1e-6
  .gb <- .s$g
  .gt <- rxFromSE(.gb)
  .g <- function(eta) {
    .p$eta <- eta
    .f(.gt, .p)
  }
  expect_equal(.f(.t, .p), (.g(.p$eta + .h) - .g(.p$eta - .h)) / (2 * .h), tolerance = 1e-6)
  # a non-finite value in the untaken branch does not reach the result
  .p$pe <- 0
  .p$eta <- 0
  .z <- .f(.t, .p)
  expect_false(is.nan(.z))
})
