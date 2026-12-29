rxTest({
  # rxControl(ssMethod = "anderson") with forward-sensitivity states: the steady state of a sensitivity is the
  # derivative of the model's, which for a slow elimination sits up to (1/(ii*k))^2 times farther from the first cycles
  # than a first-cycle residual, so the divergence ceiling of the accelerator is per order of the state.  Before, the
  # accelerator gave up at once and plain iteration needed thousands of doses (and stopped short of the steady state).
  .txt <- "
    ka <- 1.2
    d/dt(depot) <- -ka * depot
    d/dt(center) <- ka * depot - cl / v * center
    cp <- center / v
  "
  .pars <- c(cl = 2e-4, v = 30)
  .times <- c(1, 4, 12, 24)
  .ev <- et(amt = 100, cmt = "depot", ii = 24, ss = 1) |> et(.times, cmt = "center")
  # closed form of the amount in the central compartment at a steady state, ka = 1.2
  .center <- function(cl, v = 30, ii = 24, ka = 1.2, dose = 100) {
    .k <- cl / v
    dose * ka / (ka - .k) * (exp(-.k * .times) / (1 - exp(-.k * ii)) - exp(-ka * .times) / (1 - exp(-ka * ii)))
  }

  test_that("the sensitivity states of a slow elimination reach the steady state within a few hundred doses", {
    .m <- rxode2(.txt, calcSens = c("cl", "v"))
    expect_true(any(grepl("^rx__sens_", rxModelVars(.m)$state)))
    .solve <- function(...) {
      as.data.frame(rxSolve(.m, .pars, .ev, atol = 1e-12, rtol = 1e-12, maxSS = 300L, ...))
    }
    # plain iteration does not get there
    expect_warning(.solve(ssMethod = "iterate"), "maxSS")
    expect_no_warning(.aa <- .solve(ssMethod = "anderson"))
    expect_equal(.aa$center, .center(2e-4), tolerance = 1e-5)
    # the sensitivity of the amount to cl is the derivative of the closed form
    .h <- 2e-7
    .d <- (.center(2e-4 + .h) - .center(2e-4 - .h)) / (2 * .h)
    expect_equal(.aa$rx__sens_center_BY_cl__, .d, tolerance = 1e-4)
  })

  test_that("a model without sensitivities reaches the closed-form steady state", {
    .m <- rxode2(.txt)
    .aa <- as.data.frame(rxSolve(.m, .pars, .ev, atol = 1e-12, rtol = 1e-12, maxSS = 300L, ssMethod = "anderson"))
    expect_equal(.aa$center, .center(2e-4), tolerance = 1e-5)
  })

  test_that("a steady-state infusion with sensitivity states reaches the steady state within a few hundred doses", {
    .m <- rxode2(.txt, calcSens = c("cl", "v"))
    .evi <- et(amt = 100, cmt = "center", ii = 24, ss = 1, dur = 2) |> et(.times, cmt = "center")
    # closed form of the amount in the central compartment at a steady state of an infusion into it
    .cenI <- function(cl, v = 30, ii = 24, dur = 2, dose = 100) {
      .k <- cl / v
      .r <- dose / dur
      .a0 <- .r / .k * (1 - exp(-.k * dur)) * exp(-.k * (ii - dur)) / (1 - exp(-.k * ii))
      ifelse(
        .times <= dur,
        .a0 * exp(-.k * .times) + .r / .k * (1 - exp(-.k * .times)),
        (.a0 * exp(-.k * dur) + .r / .k * (1 - exp(-.k * dur))) * exp(-.k * (.times - dur))
      )
    }
    .solve <- function(...) {
      as.data.frame(rxSolve(.m, .pars, .evi, atol = 1e-12, rtol = 1e-12, maxSS = 300L, ...))
    }
    expect_warning(.solve(ssMethod = "iterate"), "maxSS")
    expect_no_warning(.aa <- .solve(ssMethod = "anderson"))
    expect_equal(.aa$center, .cenI(2e-4), tolerance = 1e-5)
    .h <- 2e-7
    .d <- (.cenI(2e-4 + .h) - .cenI(2e-4 - .h)) / (2 * .h)
    expect_equal(.aa$rx__sens_center_BY_cl__, .d, tolerance = 1e-4)
  })

  test_that("third-order sensitivity states of a slow elimination reach the steady state", {
    .m <- rxode2(.txt, calcSens = "cl", calcSens2 = "cl", calcSens3 = "cl")
    expect_true(any(grepl("_BY_cl_BY_cl_BY_cl__$", rxModelVars(.m)$state)))
    .ev3 <- et(amt = 100, cmt = "center", ii = 24, ss = 1) |> et(.times, cmt = "center")
    .e <- quote(100 * exp(-cl / 30 * t) / (1 - exp(-cl / 30 * 24)))
    .d3 <- D(D(D(.e, "cl"), "cl"), "cl")
    .ref <- vapply(.times, function(t) eval(.d3, list(cl = 2e-4, t = t)), numeric(1))
    # the third derivative of a slow elimination sits ~(1/(ii*k))^3 residuals from the first cycles: with the default
    # ssRtol = 1e-6 the stop test leaves a platform-dependent 1e-4 relative error, so the steady state is asked for
    # to 1e-8 (the accelerator and the closed-form reference are unchanged)
    .aa <- as.data.frame(rxSolve(
      .m,
      .pars,
      .ev3,
      atol = 1e-12,
      rtol = 1e-12,
      maxSS = 300L,
      ssMethod = "anderson",
      ssRtol = 1e-8
    ))
    expect_equal(.aa$rx__sens_center_BY_cl_BY_cl_BY_cl__, .ref, tolerance = 1e-4)
  })

  test_that("the orders of a sensitivity are accelerated in turn, whatever the output times", {
    .m <- rxode2(.txt, calcSens = "cl", calcSens2 = "cl", calcSens3 = "cl")
    .e <- quote(100 * exp(-cl / 30 * t) / (1 - exp(-cl / 30 * 24)))
    .d3 <- D(D(D(.e, "cl"), "cl"), "cl")
    # the output times set the largest solver step, hence the round-off of a cycle: fitted all together, the four
    # orders' repeated eigenvalue made the accelerator give up for some of them
    for (.tm in list(c(1, 4), c(1, 4, 12, 24))) {
      .ev3 <- et(amt = 100, cmt = "center", ii = 24, ss = 1) |> et(.tm, cmt = "center")
      .ref <- vapply(.tm, function(t) eval(.d3, list(cl = 2e-4, t = t)), numeric(1))
      for (.tol in c(1e-6, 1e-8)) {
        expect_no_warning(
          .aa <- as.data.frame(rxSolve(
            .m,
            .pars,
            .ev3,
            atol = 1e-12,
            rtol = 1e-12,
            maxSS = 300L,
            ssMethod = "anderson",
            ssRtol = .tol
          ))
        )
        expect_equal(.aa$rx__sens_center_BY_cl_BY_cl_BY_cl__, .ref, tolerance = 1e-4)
      }
    }
  })

  test_that("a sensitivity whose own residual crosses zero in the first cycles does not stop the accelerator", {
    # the first-order sensitivity of x' = p*a - p*k*x under a bolus every 24 h has a zero first-cycle increment at
    # the 10th dose while the model state is still far from the steady state
    .m <- rxode2("d/dt(center) <- p * 77.93736025792045 - p * (0.1 / 24) * center", calcSens = "p")
    .ev <- et(amt = 100, cmt = "center", ii = 24, ss = 1) |> et(24)
    expect_no_warning(
      .aa <- as.data.frame(rxSolve(.m, c(p = 1), .ev, atol = 1e-12, rtol = 1e-12, maxSS = 100L, ssMethod = "anderson"))
    )
    .x <- function(p) {
      .k <- 0.1 / 24
      .c <- 77.93736025792045 / .k
      .E <- exp(-p * .k * 24)
      .c + 100 * .E / (1 - .E)
    }
    .h <- 1e-4
    expect_equal(.aa$center, .x(1), tolerance = 1e-6)
    expect_equal(.aa$rx__sens_center_BY_p__, (.x(1 + .h) - .x(1 - .h)) / (2 * .h), tolerance = 1e-5)
  })

  test_that("a sensitivity that still grows is not accepted because the accelerator moved it far", {
    # y and z grow by about p*ii per dose: the steady-state derivatives are ii/a = 2^40 and 2^22 (a = 0: none)
    .m <- rxode2("d/dt(x) <- -2*x\nd/dt(y) <- p - a*y\nd/dt(z) <- p - b*z", calcSens = "p")
    for (.dur in c(0, 0.5)) {
      .ev <- et(amt = 1, cmt = "x", ii = 1, ss = 1, dur = .dur) |> et(0)
      expect_warning(
        .s <- rxSolve(.m, c(p = 0, a = 2^-40, b = 2^-22), .ev, method = "euler", hmin = 0.5, maxSS = 300L),
        "maxSS"
      )
      expect_lt(.s$rx__sens_y_BY_p__, 1000)
    }
  })

  test_that("a sensitivity that still grows is not accepted once a larger transient has died out", {
    # the sensitivity of y grows by p*ii per dose after the decaying q: its steady state is 1/a = 2^40
    .m <- rxode2(
      "param(p, a, b, kq, q0)
      d/dt(x) <- -2 * x
      d/dt(q) <- -kq * q
      q(0) <- q0
      d/dt(y) <- p * (1 + q) - a * y
      d/dt(z) <- p - b * z",
      calcSens = "p"
    )
    .check <- function(b, dur, minSS) {
      .p <- c(p = 0, a = 2^-40, b = b, kq = 0.3, q0 = 1e4)
      .ev <- et(amt = 1, cmt = "x", ii = 1, ss = 1, dur = dur) |> et(0)
      .solve <- function(ssMethod) {
        rxSolve(.m, .p, .ev, minSS = minSS, maxSS = 300L, ssMethod = ssMethod)$rx__sens_y_BY_p__
      }
      expect_warning(.aa <- .solve("anderson"), "maxSS")
      expect_warning(.it <- .solve("iterate"), "maxSS")
      expect_equal(.aa, .it, tolerance = 1e-6)
    }
    .check(2^-22, 0, 10L)
    .check(2^-16, 0.5, 3L)
  })

  test_that("a sensitivity that still grows is not accepted while a state settles to a large baseline", {
    # q moves by up to ssRtol*Q a cycle when it passes its own test, which hides the growth of the sensitivity of y
    .m <- rxode2(
      "param(p, a, b, kq, q0, Q)
      d/dt(x) <- -2 * x
      d/dt(q) <- kq * (Q - q)
      q(0) <- q0
      d/dt(y) <- p * (1 + q - Q) - a * y
      d/dt(z) <- p - b * z",
      calcSens = "p"
    )
    .ev <- et(amt = 1, cmt = "x", ii = 1, ss = 1) |> et(0)
    for (.minSS in c(3L, 10L)) {
      for (.q in c(1e3, 1e4)) {
        .p <- c(p = 0, a = 2^-40, b = 2^-24, kq = 0.3, q0 = 1e7 + .q, Q = 1e7)
        expect_warning(.s <- rxSolve(.m, .p, .ev, minSS = .minSS, maxSS = 300L), "maxSS")
        expect_lt(.s$rx__sens_y_BY_p__, 1e6)
      }
    }
  })

  test_that("a steady-state infusion longer than ii with sensitivity states reaches the steady state", {
    .m <- rxode2(.txt, calcSens = c("cl", "v"))
    .evl <- et(amt = 100, cmt = "center", ii = 24, ss = 1, dur = 30) |> et(.times, cmt = "center")
    # each dose still running at time t, plus the geometric series of the stopped ones
    .cenL <- function(cl, v = 30, ii = 24, dur = 30, dose = 100) {
      .k <- cl / v
      vapply(
        .times,
        function(t) {
          .n <- sum(t + ii * 0:1 <= dur)
          .on <- sum(1 - exp(-.k * (t + ii * (seq_len(.n) - 1))))
          .off <- exp(-.k * (t + ii * .n - dur)) * (1 - exp(-.k * dur)) / (1 - exp(-.k * ii))
          dose / dur / .k * (.on + .off)
        },
        numeric(1)
      )
    }
    .solve <- function(...) {
      as.data.frame(rxSolve(.m, .pars, .evl, atol = 1e-12, rtol = 1e-12, maxSS = 300L, ...))
    }
    expect_warning(.solve(ssMethod = "iterate"), "maxSS")
    expect_no_warning(.aa <- .solve(ssMethod = "anderson"))
    expect_equal(.aa$center, .cenL(2e-4), tolerance = 1e-5)
    .h <- 2e-7
    .d <- (.cenL(2e-4 + .h) - .cenL(2e-4 - .h)) / (2 * .h)
    expect_equal(.aa$rx__sens_center_BY_cl__, .d, tolerance = 1e-4)
  })

  test_that("two parameters up to the third order reach the steady state, with one and two compartments", {
    # the sensitivities to every parameter share the matrix of the one-cycle map with the states, a repeated eigenvalue
    # no joint fit resolves: they are solved as columns with that one matrix, order by order
    .mono <- quote(100 * exp(-cl / v * t) / (1 - exp(-cl / v * 24)))
    .s <- "((cl / v + 2 / v + 2 / 60 + sqrt((cl / v + 2 / v + 2 / 60)^2 - 4 * cl / v * 2 / 60)) / 2)"
    .l <- paste0("(cl / v * 2 / 60 / ", .s, ")")
    .part <- function(a, b) sprintf("(%s - 2 / 60) / (%s - %s) * exp(-%s * t) / (1 - exp(-%s * 24))", a, a, b, a, a)
    .bi <- str2lang(paste0("100 * (", .part(.s, .l), " + ", .part(.l, .s), ")"))
    .one <- "d/dt(center) <- -cl / v * center"
    .two <- "d/dt(center) <- -cl / v * center - 2 / v * center + 2 / 60 * peri
      d/dt(peri) <- 2 / v * center - 2 / 60 * peri"
    .cases <- list(list(.one, .mono, c(2e-1, 2e-3, 2e-4)), list(.two, .bi, c(2e-1, 2e-2)))
    .by <- list(character(0), "cl", "v", c("cl", "cl"), c("v", "cl"), c("cl", "cl", "cl"))
    for (.case in .cases) {
      .m <- rxode2(.case[[1]], calcSens = c("cl", "v"), calcSens2 = c("cl", "v"), calcSens3 = "cl")
      for (.cl in .case[[3]]) {
        for (.tm in list(c(1, 4), 24, c(0.5, 1, 2, 4, 8, 12, 24), c(0.1, 23.9))) {
          .ev <- et(amt = 100, cmt = "center", ii = 24, ss = 1) |> et(.tm, cmt = "center")
          for (.ctl in list(list(), list(atol = 1e-12, rtol = 1e-12, ssRtol = 1e-8, maxSS = 300L))) {
            expect_no_warning(.r <- as.data.frame(do.call(rxSolve, c(list(.m, c(cl = .cl, v = 30), .ev), .ctl))))
            for (.b in .by) {
              .e <- Reduce(D, .b, .case[[2]])
              .n <- if (length(.b)) paste0("rx__sens_center_BY_", paste(.b, collapse = "_BY_"), "__") else "center"
              .ref <- vapply(.tm, function(t) eval(.e, list(cl = .cl, v = 30, t = t)), numeric(1))
              expect_equal(.r[[.n]], .ref, tolerance = 1e-5, label = paste(.n, .cl))
            }
          }
        }
      }
    }
  })

  test_that("saturable elimination: the sensitivities are those of a long plain iteration", {
    .p <- c("vm", "km")
    .m <- rxode2("d/dt(center) <- -vm * center / v / (km + center / v)", calcSens = .p, calcSens2 = .p)
    for (.dur in c(0, 2, 30)) {
      .ev <- et(amt = 100, cmt = "center", ii = 24, ss = 1, dur = .dur) |> et(c(1, 12, 24), cmt = "center")
      .solve <- function(...) {
        as.data.frame(rxSolve(.m, c(vm = 5, km = 1, v = 30), .ev, atol = 1e-12, rtol = 1e-12, ...))
      }
      expect_no_warning(.aa <- .solve(ssRtol = 1e-8, maxSS = 100L))
      expect_equal(.aa, .solve(ssMethod = "iterate", ssRtol = 1e-12, ssAtol = 1e-12), tolerance = 1e-6)
    }
  })

  test_that("a conserved sum (singular I - Phi) keeps its start value, whatever the round-off", {
    .m <- rxode2(
      "d/dt(depot) = -ka*depot
      d/dt(central) = ka*depot - k*central - kon*central*r + koff*rc
      d/dt(r) = -kon*central*r + koff*rc
      d/dt(rc) = kon*central*r - koff*rc
      r(0) = exp(tb)",
      calcSens = c("k", "tb")
    )
    for (.d in c(0, 1e-15, 1e-13)) {
      .ev <- et(amt = 100, cmt = "depot", ii = 12, ss = 1) |> et(c(1, 4, 8, 12))
      .p <- c(ka = 1.2, k = 0.3 * (1 + .d), tb = 2, kon = 0.02, koff = 0.5)
      expect_no_warning(.r <- as.data.frame(rxSolve(.m, .p, .ev, atol = 1e-10, rtol = 1e-10, ssRtol = 1e-10)))
      expect_equal(.r$r + .r$rc, rep(exp(2), 4), tolerance = 1e-7)
      expect_equal(.r$rx__sens_r_BY_tb__ + .r$rx__sens_rc_BY_tb__, rep(exp(2), 4), tolerance = 1e-7)
      expect_lt(max(abs(.r$rx__sens_r_BY_k__ + .r$rx__sens_rc_BY_k__)), 1e-6)
    }
  })

  test_that("ss = 2 on top of other doses and a reset before a steady-state dose match the closed form", {
    .ka <- "(100 * ka / (ka - cl / v))"
    .one <- function(t) sprintf("%s * (exp(-cl / v * (%s)) - exp(-ka * (%s)))", .ka, t, t)
    .ss <- function(t) {
      .f <- function(k) sprintf("exp(-%s * (%s)) / (1 - exp(-%s * 24))", k, t, k)
      sprintf("%s * (%s - %s)", .ka, .f("cl / v"), .f("ka"))
    }
    .dose <- function(ev, time, ss) et(ev, amt = 100, cmt = "depot", time = time, ii = 24, ss = ss)
    .cases <- list(
      list(et(amt = 100, cmt = "depot") |> .dose(36, 2), paste(.one("t"), "+", .ss("t - 36"))),
      list(
        et(amt = 100, cmt = "depot", ii = 24, ss = 1) |> .dose(12, 2) |> .dose(36, 2),
        paste(.ss("t"), "+", .ss("t - 12"), "+", .ss("t - 36"))
      ),
      list(et(amt = 100, cmt = "depot") |> et(time = 30, evid = 3) |> .dose(36, 1), .ss("t - 36")),
      list(et(amt = 100, cmt = "depot", ii = 24, ss = 1) |> et(time = 30, evid = 3) |> .dose(36, 2), .ss("t - 36"))
    )
    .m <- rxode2(
      "d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center",
      calcSens = c("cl", "v"), calcSens2 = c("cl", "v"), calcSens3 = "cl"
    )
    .tm <- c(37, 40, 47.5, 59)
    for (.case in .cases) {
      for (.cl in c(2, 2e-2)) {
        .ev <- et(.case[[1]], .tm, cmt = "center")
        .p <- c(cl = .cl, v = 30, ka = 1.2)
        expect_no_warning(.r <- as.data.frame(rxSolve(.m, .p, .ev, atol = 1e-10, rtol = 1e-10)))
        .r <- .r[match(.tm, .r$time), ]
        for (.b in list(character(0), "cl", "v", c("cl", "cl"), c("v", "cl"), c("cl", "cl", "cl"))) {
          .e <- Reduce(D, .b, str2lang(.case[[2]]))
          .n <- if (length(.b)) paste0("rx__sens_center_BY_", paste(.b, collapse = "_BY_"), "__") else "center"
          .ref <- vapply(.tm, function(t) eval(.e, c(as.list(.p), t = t)), numeric(1))
          expect_equal(.r[[.n]], .ref, tolerance = 1e-5, label = paste(.n, .cl))
        }
      }
    }
  })

  test_that("a small sensitivity beside very large ones is as accurate as the solver allows", {
    # the model states and the lower orders have to be solved further than the steady-state tolerance: a small
    # derivative depends on their last digits
    .m <- rxode2(
      "d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center",
      calcSens = c("ka", "cl"), calcSens2 = c("ka", "cl"), calcSens3 = "cl"
    )
    .ev <- et(amt = 100, cmt = "depot", ii = 24, ss = 1, dur = 30) |> et(c(1, 4, 12, 24), cmt = "depot")
    .solve <- function(...) as.matrix(as.data.frame(rxSolve(.m, c(ka = 1.5, cl = 0.1, v = 32), .ev, ...)))[, -1]
    .r <- .solve()
    .ref <- .solve(atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-10)
    .err <- apply(abs(.r - .ref), 2, max) / pmax(apply(abs(.ref), 2, max), 1e-3)
    expect_lt(max(.err), 1e-4)
  })
})
