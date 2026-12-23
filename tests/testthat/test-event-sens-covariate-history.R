# The second-order jump terms of a modeled alag()/f() carry the right-hand side's Jacobian as C text of
# their own.  A history call of a covariate there must be named as in the model's own code.
rxTest({
  .ode <- "\nd/dt(depot) <- -ka*depot\nd/dt(cen) <- ka*depot - cl/v*cen*(1+0.3*prev)"
  .ev <- as.data.frame(
    et(amt = 100, cmt = "depot") |>
      et(amt = 100, time = 6, cmt = "depot") |>
      et(c(0.7, 1.3, 3, 5, 6.3, 7.1, 9, 12))
  )
  # constant: a lagged covariate that changes at a moved record is not in the sensitivities of either order
  .ev$wt <- 73
  .p <- c(tf = 0.2, ka = 1.1, cl = 0.8, v = 5)

  test_that("second order with a history call of a covariate and a modeled alag() loads and is right", {
    for (.h in c(
      "prev <- 1 + lag0(wt, 1)/70",
      "prev <- 1 + lag0(wt)/70",
      "prev <- 0\nif (lag0(wt, 1) > 70) {\nprev <- 1\n}",
      "prev <- 1 + (lag0(wt, 1) + diff0(wt))/70"
    )) {
      .m <- paste0(.h, "\nalag(depot) <- 0.4*exp(tf)", .ode)
      .g <- rxode2(.m, calcSens = "tf", calcSens2 = "tf")
      .s <- function(tf) {
        .q <- .p
        .q["tf"] <- tf
        rxSolve(.g, .q, .ev, returnType = "data.frame", atol = 1e-12, rtol = 1e-12)
      }
      .h2 <- 1e-4
      .fd <- (.s(0.2 + .h2)$rx__sens_cen_BY_tf__ - .s(0.2 - .h2)$rx__sens_cen_BY_tf__) / (2 * .h2)
      expect_equal(.s(0.2)$rx__sens_cen_BY_tf_BY_tf__, .fd, tolerance = 1e-5, info = .h)
    }
  })
})
