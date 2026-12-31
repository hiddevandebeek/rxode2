rxTest({
  test_that("an addl repeat without a lag is interpolated by a linear covariate (#3068)", {
    mods <- list(
      rxode2("d/dt(central) <- 0\nf(central) <- WT"),
      rxode2("d/dt(central) <- -0.1*central\nf(central) <- WT\nalag(central) <- 0.1*WT")
    )
    obs <- data.frame(time = c(0, 5, 10, 15, 20), evid = 0, amt = 0, rate = 0, ii = 0, addl = 0)
    # a straight line: linear interpolation is exact, so the rows written out with
    # the covariate at each time are the truth
    wt <- function(d) transform(d[order(d$time, -d$evid), ], WT = 1 + time / 10)
    for (m in mods) {
      for (rate in c(0, 4)) {
        dose <- data.frame(time = 2, evid = 1, amt = 10, rate = rate, ii = 6, addl = 2)
        rows <- dose[c(1, 1, 1), ]
        rows$time <- c(2, 8, 14)
        rows$addl <- 0
        a <- rxSolve(m, NULL, wt(rbind(obs, dose)), covsInterpolation = "linear", addlKeepsCov = FALSE)
        b <- rxSolve(m, NULL, wt(rbind(obs, rows)), covsInterpolation = "linear")
        expect_equal(a$central[a$time %in% obs$time], b$central[b$time %in% obs$time], tolerance = 1e-6)
      }
    }
  })
})
