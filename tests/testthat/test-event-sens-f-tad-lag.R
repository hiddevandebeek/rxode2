rxTest({
  # f() reading the dose times: with a modeled alag() the tlast() of a dose is its
  # arrival, so it moves with the lag's parameters.
  .ctl <- list(method = "dop853", atol = 1e-12, rtol = 1e-12)

  test_that("first- and second-order sensitivities of f() reading dose times with alag()", {
    .p <- c("eta_lag", "eta_cl")
    .th <- c(eta_lag = 0.1, eta_cl = -0.2)
    .lag1 <- "alag(depot) <- exp(-0.7 + 0.4 * eta_lag - 0.2 * eta_cl)\n"
    .lag2 <- paste0(.lag1, "alag(central) <- exp(-0.3 - 0.5 * eta_lag)\n")
    .obs <- seq(0.13, 16, 0.37)
    .two <- et(time = 1, amt = 40) |>
      et(time = 5, amt = 40) |>
      et(.obs)
    .mix <- et(time = 1, amt = 40, cmt = "depot") |>
      et(time = 4, amt = 20, cmt = "central") |>
      et(time = 9, amt = 40, cmt = "depot") |>
      et(time = 13, amt = 20, cmt = "central") |>
      et(.obs)
    # the compartment f() reads is dosed before the one that f() scales
    .mix2 <- et(time = 1, amt = 20, cmt = "central") |>
      et(time = 4, amt = 40, cmt = "depot") |>
      et(time = 9, amt = 40, cmt = "depot") |>
      et(time = 13, amt = 20, cmt = "central") |>
      et(.obs)
    .rate <- et(time = 1, amt = 40, rate = 15) |>
      et(time = 9, amt = 40, rate = 15) |>
      et(.obs)
    .cases <- list(
      list(.lag1, "f(depot) <- exp(-0.05 * tad())", .two),
      list(.lag1, "f(depot) <- exp(-0.05 * tlast())", .two),
      list(.lag1, "f(depot) <- exp(-0.05 * tad(depot) - 0.02 * tlast(depot))", .two),
      list(.lag2, "f(depot) <- exp(-0.05 * tfirst())", .two),
      list(.lag2, "f(depot) <- exp(-0.05 * tafd())", .two),
      list(.lag2, "f(depot) <- exp(-0.05 * tlast0())", .two),
      list(.lag2, "f(depot) <- exp(-0.05 * tad0())", .two),
      list(.lag2, "f(depot) <- exp(-0.05 * tad(central))", .mix2),
      list(.lag2, "f(central) <- exp(-0.05 * tad(depot))", .mix),
      list(.lag2, "f(depot) <- exp(-0.05 * tad())", .rate),
      list(.lag2, "f(depot) <- exp(-0.05 * tad0())", .rate),
      list(.lag2, "f(depot) <- exp(-0.05 * tlast())", .rate)
    )
    for (.c in .cases) {
      .mod <- paste0(
        "d/dt(depot) <- -depot\nd/dt(central) <- depot - exp(eta_cl) / 5 * central\n",
        .c[[1]],
        .c[[2]]
      )
      .m <- rxode2(.mod)
      .mj <- rxode2(.mod, calcSens = .p, calcSens2 = .p, eventSens = "jump")
      .solve <- function(m, pr) do.call(rxSolve, c(list(m, pr, .c[[3]]), .ctl))
      .s <- .solve(.mj, .th)
      .v <- function(d1, d2) .solve(.m, .th + c(d1, d2))$central
      .h <- 1e-5
      .H <- 3e-4
      .fd <- list(
        eta_lag = (.v(.h, 0) - .v(-.h, 0)) / (2 * .h),
        eta_cl = (.v(0, .h) - .v(0, -.h)) / (2 * .h),
        eta_lag_BY_eta_lag = (.v(.H, 0) - 2 * .v(0, 0) + .v(-.H, 0)) / .H^2
      )
      for (.n in names(.fd)) {
        .tol <- if (.n %in% .p) 1e-5 else 1e-4
        expect_equal(
          .s[[paste0("rx__sens_central_BY_", .n, "__")]],
          .fd[[.n]],
          tolerance = .tol,
          info = paste(.c[[2]], .n)
        )
      }
    }
  })

  test_that("third order of f() reading tafd()/tafd0(), whose first dose a later dose does not move", {
    .mod <- function(f) {
      paste0(
        "d/dt(central) <- -exp(-1.4) * central\n",
        "alag(central) <- exp(ll)\n",
        "f(central) <- exp(lf) * (1 + 0.02 * ",
        f,
        ")\n"
      )
    }
    .th <- c(lf = -0.25, ll = -0.6)
    .ev <- et(time = 0.3, amt = 80) |>
      et(time = 5, amt = 60) |>
      et(seq(0.71, 16, 1.37))
    for (.f in c("tafd()", "tafd0()", "tafd0(central)", "tad0()")) {
      .m2 <- rxode2(.mod(.f), calcSens = names(.th), calcSens2 = names(.th), eventSens = "jump")
      .m3 <- rxode2(.mod(.f), calcSens = names(.th), calcSens2 = names(.th), calcSens3 = names(.th), eventSens = "jump")
      .solve <- function(m, pr) do.call(rxSolve, c(list(m, pr, .ev), .ctl))
      .s <- .solve(.m3, .th)
      .h <- 1e-5
      for (.n in names(.th)) {
        .d <- .h * (names(.th) == .n)
        .hi <- .solve(.m2, .th + .d)
        .lo <- .solve(.m2, .th - .d)
        for (.w in c("lf_BY_lf", "lf_BY_ll", "ll_BY_ll")) {
          .col <- paste0("rx__sens_central_BY_", .w)
          expect_equal(
            .s[[paste0(.col, "_BY_", .n, "__")]],
            (.hi[[paste0(.col, "__")]] - .lo[[paste0(.col, "__")]]) / (2 * .h),
            tolerance = 1e-5,
            info = paste(.f, .w, .n)
          )
        }
      }
    }
  })
})
