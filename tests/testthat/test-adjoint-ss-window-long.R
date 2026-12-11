rxTest({
  withr::local_options(rxode2.useLinCmt = FALSE)

  # The seeded adjoint gradient (liblsodaadj) of a steady-state (ss = 1, 2) modeled infusion LONGER than ii whose
  # bioavailability f() and rate() / dur() move with etas, against central differences: the earlier periods' infusions
  # still run after the steady state, each ending at a pushed stop where the copies of the record get their bolus
  # (its amount moves with F, its time with the duration) and the copies' own rate runs over every window.  A duration
  # within 1e-3 ii of a multiple of ii is declined (a stop and the start nearly coincide).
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
  .obs <- c(0.35, 0.7, 1.4, 2.2, 4.3, 6.1, 8.3, 11.9, 13.1, 25.7, 30.2, 41.3)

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
        .h <- 2e-4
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
    .cs <- function(...) c("tcl", "tF", .th, ...)
    for (.dm in c(1.5, 3.2)) {
      # the duration is .dm intervals: F amt / R (rate) or the dur parameter (dur) at the typical eta of F
      .p <- .p0
      if (.w == "rate") {
        .p["trate"] <- log(exp(-0.3) * 100 / (.dm * 12))
      } else {
        .p["tdur"] <- log(.dm * 12)
      }
      for (.ss in 1:2) {
        test_that(paste("adjoint gradient of an ss infusion longer than ii:", .w, .dm, "ii, ss =", .ss), {
          # (ss = 2: an ordinary dose before it)
          .ev <- et(
            amt = 100,
            time = if (.ss == 2) 7 else 0,
            cmt = "cent",
            rate = if (.w == "rate") -1 else -2,
            ii = 12,
            ss = .ss
          )
          .o <- .obs + (if (.ss == 2) 7 else 0)
          .ev <- .ev |> et(.o)
          if (.ss == 2) {
            .ev <- .ev |> et(amt = 60, time = 0, cmt = "cent")
          }
          .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[1]), c("eta.F", "eta.R"), .ev, .p, .cs("eta.F", "eta.R"), .o)
          .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[2]), "eta.F", .ev, .p, .cs("eta.F"), .o)
          .grad(.mk(.w, .lin, "exp(tF+eta.F)", .rr[3]), "eta.F", .ev, .p, .cs("eta.F"), .o)
          .grad(.mk(.w, .lin, "exp(tF)", .rr[1]), "eta.R", .ev, .p, .cs("eta.R"), .o)
          .grad(
            .mk(.w, .mm, "exp(tF+eta.F)", .rr[1]),
            c("eta.F", "eta.R"),
            .ev,
            .p,
            c(.cs("eta.F", "eta.R"), "vm"),
            .o
          )
        })
      }
    }
    test_that(
      paste("adjoint gradient of an ss infusion longer than ii: ordinary boluses after it and two subjects,", .w),
      {
        .p <- .p0
        if (.w == "rate") {
          .p["trate"] <- log(exp(-0.3) * 100 / (1.5 * 12))
        } else {
          .p["tdur"] <- log(1.5 * 12)
        }
        .base <- .mk(.w, .lin, "exp(tF+eta.F)", .rr[1])
        .dirs <- c("eta.F", "eta.R", "eta.cl")
        .cs2 <- c("tcl", "tF", .th, "eta.F", "eta.R", "eta.cl")
        .r <- if (.w == "rate") -1 else -2
        .o <- c(0.35, 3.1, 7.7, 13.1, 21.3, 26.9, 33, 41)
        .ev <- .ev1(.w, 1) |>
          et(amt = 40, time = 20, cmt = "cent") |>
          et(amt = 30, time = 31, cmt = "cent") |>
          et(.o)
        .grad(.base, .dirs, .ev, .p, .cs2, .o)
        .ev <- rbind(
          data.frame(.ev1(.w, 1, 100) |> et(.obs), id = 1),
          data.frame(.ev1(.w, 2, 70) |> et(.obs), id = 2)
        )
        .grad(.base, .dirs, .ev, .p, .cs2, .obs)
      }
    )
  }

  test_that("a modeled ss infusion lasting exactly a multiple of ii is declined, not differentiated wrongly", {
    # no eta in F or in the rate: the duration is exactly 2 ii
    .p <- .p0
    .p["trate"] <- log(exp(-0.3) * 100 / 24)
    .txt <- .mk("rate", .lin, "exp(tF)", "exp(trate)")
    .ev <- .ev1("rate", 1) |> et(.obs)
    .cov <- list(list(matrix(stats::rnorm(length(.obs)), length(.obs), 1)))
    .r <- rxSolveAdjointSeeded(
      .txt,
      as.data.frame(.ev) |> transform(id = 1L),
      .p,
      c("tcl", "tF", "trate"),
      .cov,
      method = "liblsodaadj",
      atol = 1e-11,
      rtol = 1e-11,
      ssAtol = 1e-11,
      ssRtol = 1e-11,
      maxSS = 100000L
    )
    expect_true(all(!is.finite(unlist(.r$grad))) || any(.r$ok != 1L))
  })
})
