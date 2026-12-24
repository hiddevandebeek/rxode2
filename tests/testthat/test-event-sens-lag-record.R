rxTest({
  # alag() moves the dose's record, and with it the time where lag0(), first()
  # and the other record reads in d/dt() step to the next record's value: the
  # sensitivities jump by that difference of the right-hand side.
  .ev <- as.data.frame(
    et(amt = 100, cmt = "depot") |>
      et(amt = 100, time = 6, cmt = "depot") |>
      et(c(0.7, 1.3, 3, 5, 6.3, 7.1, 9, 12))
  )
  .ev$wt <- 60 + 3 * .ev$time
  .p <- c(tf = 0.2, tcl = -0.2)
  .ode <- "
    alag(depot) <- 0.4 * exp(tf)
    d/dt(depot) <- -1.1 * depot
    d/dt(cen) <- 1.1 * depot - exp(tcl) / 5 * cen * (1 + 0.3 * prev)"
  .cs <- c("tf", "tcl")
  .name <- function(...) paste0("rx__sens_cen_BY_", paste(c(...), collapse = "_BY_"), "__")

  # largest relative error of orders 1 to 3 against central differences of the
  # order below
  .worst <- function(prev, ev = .ev, ...) {
    .m <- rxode2(paste0(prev, .ode), calcSens = .cs, calcSens2 = .cs, calcSens3 = .cs)
    .solve <- function(p) {
      rxSolve(.m, p, ev, returnType = "data.frame", atol = 1e-12, rtol = 1e-12,
              atolSens = 1e-12, rtolSens = 1e-12, ...)
    }
    .s <- .solve(.p)
    .d <- lapply(stats::setNames(.cs, .cs), function(q) {
      .hi <- .lo <- .p
      .hi[q] <- .hi[q] + 3e-5
      .lo[q] <- .lo[q] - 3e-5
      (.solve(.hi) - .solve(.lo)) / 6e-5
    })
    .err <- function(col, r) max(abs(.s[[col]] - r)) / max(abs(r), 1e-8)
    .w <- c(first = 0, second = 0, third = 0)
    for (q in .cs) {
      .w[1] <- max(.w[1], .err(.name(q), .d[[q]]$cen))
      for (p in .cs) {
        .w[2] <- max(.w[2], .err(.name(p, q), .d[[q]][[.name(p)]]))
        for (r in .cs) {
          .w[3] <- max(.w[3], .err(.name(r, p, q), .d[[q]][[.name(r, p)]]))
        }
      }
    }
    .w
  }

  .expectExact <- function(w, label) {
    expect_lt(w[["first"]], 1e-5, label = paste(label, "first order"))
    expect_lt(w[["second"]], 1e-4, label = paste(label, "second order"))
    expect_lt(w[["third"]], 1e-3, label = paste(label, "third order"))
  }

  test_that("sensitivities jump where alag() moves a record that lag0() reads", {
    for (.h in c("lw <- lag0(wt, 1)\nprev <- 1 + lw / 70",
                 "lw <- lag0(wt)\ndw <- diff0(wt)\nfw <- first(wt)\nprev <- 1 + (lw + dw) / 70 + fw / 700")) {
      for (.ci in c("locf", "nocb")) {
        .expectExact(.worst(.h, covsInterpolation = .ci), paste(.h, .ci))
      }
    }
  })

  test_that("the jump holds for a lagged infusion", {
    .evi <- .ev
    .evi$rate <- ifelse(.evi$evid == 1, 50, 0)
    .expectExact(.worst("lw <- lag0(wt, 1)\nprev <- 1 + lw / 70", ev = .evi), "infusion")
  })
})
