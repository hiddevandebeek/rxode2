rxTest({
  # the record etTrans() adds at a lagged dose's data time must not change which
  # row's covariates are read among records that share that time (rxode2#3120)
  test_that("lagged doses at one time with different covariates read as without alag()", {
    mm <- paste0(
      "f(central) = WT/70\nalag(central) = 1\n",
      "d/dt(central) = -0.1*central\nd/dt(depot) = -depot\nd/dt(x) = WT\n"
    )
    m <- rxode2(mm)
    # by hand: the same model without alag(), the doses written where they land
    m0 <- rxode2(sub("alag(central) = 1\n", "", mm, fixed = TRUE))
    d <- data.frame(
      time = c(0, 1, 1, 2.5, 4, 7),
      evid = c(0, 1, 1, 0, 0, 0),
      amt = c(0, 100, 100, 0, 0, 0),
      cmt = c("central", "depot", "central", rep("central", 3)),
      WT = c(20, 70, 140, 70, 70, 70)
    )
    for (interp in c("locf", "nocb", "linear", "midpoint")) {
      a <- rxSolve(m, d, covsInterpolation = interp, returnType = "data.frame")
      b <- rxSolve(m, d[c(1, 3, 2, 4:6), ], covsInterpolation = interp, returnType = "data.frame")
      r <- rxSolve(m0, d, covsInterpolation = interp, returnType = "data.frame")
      expect_equal(b$x, a$x, info = interp)
      expect_equal(b$central, a$central, info = interp)
      expect_equal(a$x, r$x, tolerance = 1e-5, info = interp)
    }
    tr <- etTrans(d, m)
    expect_equal(etTrans(tr, m)$WT, tr$WT)
  })
})
