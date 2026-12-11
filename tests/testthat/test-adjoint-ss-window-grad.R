rxTest({
  withr::local_options(rxode2.useLinCmt = FALSE)

  # The seeded adjoint gradient (liblsodaadj) of a steady-state (ss = 1, 2) modeled infusion shorter than ii whose
  # bioavailability f() and rate() / dur() move with etas, against central differences: every period of the steady state
  # carries the copies over the source's window (their rate over the window, their bolus at the moving stop).
  .tan <- function(j, k) paste0("rx_as_", j, "_", k)
  .lin <- "d/dt(cent) <- -cl/v*cent"
  .mm <- "d/dt(cent) <- -vm*cent/(km+cent)"
  .mk <- function(w, eqs, f, r) {
    paste0("cl <- exp(tcl+eta.cl); v <- exp(tv)\n", eqs, "\nf(cent) <- ", f, "\n", w, "(cent) <- ", r)
  }
  .p0 <- c(
    tcl = -1,
    tv = 1,
    tF = -0.3,
    trate = log(40),
    tdur = 0.2,
    eta.F = 0.2,
    eta.R = 0.15,
    eta.cl = 0.1,
    vm = 20,
    km = 20
  )
  .obs <- c(0.35, 0.7, 1.4, 2.2, 4.3, 6.1, 8.3, 11.9, 13.1, 25.7)

  # the gradient over the parameters cs of sum(cov * state at the observations), seeded adjoint and central differences
  .grad <- function(base, dirs, ev, p, cs, obs, tol = 1e-7) {
    .mj <- rxode2(base, calcSens = dirs)
    .l <- strsplit(rxNorm(.mj), "\n", fixed = TRUE)[[1]]
    .l <- .l[startsWith(.l, "d/dt(rx__sens_")]
    .l <- gsub("rx__sens_(.+?)_BY_(.+?)__", "rx_as_\\1_\\2", .l, perl = TRUE)
    .h <- .rxAdjointDoseTangents(base, dirs, .tan, "infusion")
    expect_null(.h$why)
    .txt <- paste(c(.h$lines, base, .l), collapse = "\n")
    .st <- rxModelVars(rxode2(.txt))$state
    .ev <- as.data.frame(ev)
    if (is.null(.ev$id)) {
      .ev$id <- 1L
    }
    .ids <- sort(unique(.ev$id))
    set.seed(11)
    .cov <- lapply(.ids, function(i) matrix(stats::rnorm(length(obs) * length(.st)), length(obs), length(.st)))
    .r <- rxSolveAdjointSeeded(
      .txt,
      .ev,
      p,
      cs,
      list(.cov),
      method = "liblsodaadj",
      atol = 1e-11,
      rtol = 1e-11,
      ssAtol = 1e-11,
      ssRtol = 1e-11,
      maxSS = 100000L
    )
    expect_equal(.r$ok, rep(1L, length(.ids)))
    .x <- .rxAdjointExpand(.txt, cs, slots = FALSE)
    .m <- rxode2(.x$text)
    .s0 <- rxModelVars(.m)$state[seq_along(.st)]
    .f <- function(q) {
      .s <- as.data.frame(rxSolve(
        .m,
        q,
        ev,
        atol = 1e-13,
        rtol = 1e-13,
        ssAtol = 1e-13,
        ssRtol = 1e-13,
        maxSS = 100000L
      ))
      .v <- 0
      if (is.null(.s$id)) {
        .s$id <- .ids[1]
      }
      for (.k in seq_along(.ids)) {
        .d <- .s[.s$id == .ids[.k] & .s$time %in% obs, .s0]
        .v <- .v + sum(.cov[[.k]] * as.matrix(.d))
      }
      .v
    }
    .fd <- vapply(
      cs,
      function(.n) {
        .h <- 1e-3
        .w <- function(d) {
          .q <- p
          .q[.n] <- .q[.n] + d
          .f(.q)
        }
        (-.w(2 * .h) + 8 * .w(.h) - 8 * .w(-.h) + .w(-2 * .h)) / (12 * .h)
      },
      numeric(1)
    )
    .a <- unname(colSums(matrix(.r$grad[[1]], length(.ids))))
    expect_equal(.a, unname(.fd), tolerance = tol)
  }
  .ev1 <- function(w, ss, amt = 100) {
    et(amt = amt, cmt = "cent", rate = if (w == "rate") -1 else -2, ii = 12, ss = ss)
  }

  for (.w in c("rate", "dur")) {
    .th <- if (.w == "rate") "trate" else "tdur"
    .rr <- c(paste0("exp(", .th, "+eta.R)"), paste0("exp(", .th, ")"), paste0("exp(", .th, "+eta.F)"))
    for (.ss in 1:2) {
      test_that(paste("adjoint gradient of an ss infusion window copy:", .w, "ss =", .ss), {
        .ev <- .ev1(.w, .ss) |> et(.obs)
        .cs <- function(...) c("tcl", "tF", .th, ...)
        .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[1]), c("eta.F", "eta.R"), .ev, .p0, .cs("eta.F", "eta.R"), .obs)
        .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[2]), "eta.F", .ev, .p0, .cs("eta.F"), .obs)
        .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[3]), "eta.F", .ev, .p0, .cs("eta.F"), .obs)
        .grad(.mk(.w, .lin, "exp(tF)", .rr[1]), "eta.R", .ev, .p0, .cs("eta.R"), .obs)
        .grad(
          .mk(.w, .mm, "exp(tF+eta.F)", .rr[1]),
          c("eta.F", "eta.R"),
          .ev,
          .p0,
          c(.cs("eta.F", "eta.R"), "vm"),
          .obs
        )
        .grad(.mk(.w, .mm, "exp(tF+eta.F)", .rr[2]), "eta.F", .ev, .p0, c(.cs("eta.F"), "vm"), .obs)
      })
    }
    test_that(paste("adjoint gradient of an ss infusion window copy: more doses, etas and subjects,", .w), {
      .base <- .mk(.w, .lin, "exp(tF+eta.F)", .rr[1])
      .cs <- c("tcl", "tF", .th, "eta.F", "eta.R", "eta.cl")
      .dirs <- c("eta.F", "eta.R", "eta.cl")
      .r <- if (.w == "rate") -1 else -2
      # several doses after the ss dose (the same kind, and a bolus), an eta in the clearance as well
      .ev <- .ev1(.w, 1) |>
        et(amt = 60, time = 6, cmt = "cent", rate = .r) |>
        et(amt = 40, time = 20, cmt = "cent") |>
        et(amt = 50, time = 30, cmt = "cent", rate = .r) |>
        et(c(0.35, 3.1, 7.7, 13.1, 21.3, 26.9, 33, 41))
      .grad(.base, .dirs, .ev, .p0, .cs, c(0.35, 3.1, 7.7, 13.1, 21.3, 26.9, 33, 41))
      # an ss = 2 dose on top of the doses before it
      .ev <- et(amt = 70, time = 0, cmt = "cent", rate = .r) |>
        et(amt = 100, time = 30, cmt = "cent", rate = .r, ii = 12, ss = 2) |>
        et(c(5.3, 28, 31.1, 36.2, 42.9, 55.3))
      .grad(.base, .dirs, .ev, .p0, .cs, c(5.3, 28, 31.1, 36.2, 42.9, 55.3))
      # two subjects with different doses
      .ev <- rbind(
        data.frame(.ev1(.w, 1, 100) |> et(.obs), id = 1),
        data.frame(.ev1(.w, 2, 70) |> et(.obs), id = 2)
      )
      .grad(.base, .dirs, .ev, .p0, .cs, .obs)
    })
  }
})
