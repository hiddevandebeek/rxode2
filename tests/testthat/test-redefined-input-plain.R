rxTest({
  # a covariate or parameter that the model assigns more than once, or gives a
  # constant in one branch, still starts as the value it is given
  test_that("an input assigned again starts as the input", {
    withr::local_options(rxode2.useLinCmt = FALSE)
    .d <- data.frame(time = 0:3, amt = c(100, 0, 0, 0), evid = c(1, 0, 0, 0), wt = c(60, 60, 80, 80))
    .cp <- function(txt) {
      .m <- rxode2(paste0(txt, "\nd/dt(center) <- -0.1 * center\ncp <- wt"))
      expect_true("wt" %in% .m$params)
      rxSolve(.m, .d, returnType = "data.frame")$cp
    }
    expect_equal(.cp("wt <- wt / 2\nwt <- wt * 3"), c(90, 120, 120))
    expect_equal(.cp("if (wt > 70) {\nwt <- 70\n}"), c(60, 70, 70))
    expect_equal(.cp("if (wt > 70) {\nwt <- wt / 2\n} else {\nwt <- wt * 2\n}"), c(120, 40, 40))
    expect_equal(.cp("x <- wt\nwt <- wt * 3\nwt <- 5"), c(5, 5, 5))
    # one constant outside a branch stays the default of a parameter
    expect_equal(rxModelVars("d/dt(a) <- -k * a\nk <- 0.1")$ini, c(k = 0.1))
  })
})
