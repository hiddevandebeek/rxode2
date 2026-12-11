rxTest({
  withr::local_options(rxode2.useLinCmt = FALSE)

  # The tangent T = dx/deta of a steady-state (ss = 1, 2) modeled infusion whose bioavailability f() and
  # rate() / dur() move with etas.  Every period of the periodic state carries the derivative of its dose
  # input: a rate part R_k over the window and a bolus r D_k = A F_k - R_k D (rate) or r D_k (dur) at the
  # moving stop, and the running infusion's remaining part after the ss solve.

  # closed form: 1-compartment x' = -k x + u(t), windows [n ii, n ii + D) of rate r, summed over past periods
  .k <- 0.3
  .resp <- function(t, s, r, D) {
    ifelse(
      t < s,
      0,
      r / .k * ifelse(t < s + D, 1 - exp(-.k * (t - s)), exp(-.k * (t - s - D)) * (1 - exp(-.k * D)))
    )
  }
  .ii <- 12
  .A <- 100
  .ssx <- function(t, r, D) sum(.resp(t, -(0:800) * .ii, r, D))
  .reg <- function(w, eta) {
    # dur > ii for the long window, both etas move F and the rate / duration at different weights
    .F <- exp(0.2 + eta)
    if (w == "rate") {
      .R <- exp(log(6) + eta * 0.5)
      c(D = .F * .A / .R, r = .R)
    } else {
      .D <- exp(log(20) + eta * 0.5)
      c(D = .D, r = .F * .A / .D)
    }
  }
  for (.w in c("rate", "dur")) {
    test_that(paste("closed form tangent of a periodic infusion,", .w), {
      .h <- 1e-5
      .p <- .reg(.w, 0.1)
      .pp <- .reg(.w, 0.1 + .h)
      .pm <- .reg(.w, 0.1 - .h)
      .d <- (.pp - .pm) / (2 * .h)
      for (.t in c(0.5, 3.1, 7)) {
        .fd <- (.ssx(.t, .pp["r"], .pp["D"]) - .ssx(.t, .pm["r"], .pm["D"])) / (2 * .h)
        # rate part on every window plus the bolus r D_k at every stop
        .tb <- -(0:800) * .ii + .p["D"]
        .win <- sum(.resp(.t, -(0:800) * .ii, .d["r"], .p["D"]))
        .bol <- sum(ifelse(.t >= .tb, .p["r"] * .d["D"] * exp(-.k * (.t - .tb)), 0))
        expect_equal(unname(.win + .bol), unname(.fd), tolerance = 1e-7)
      }
    })
  }

  .tan <- function(j, k) paste0("rx_as_", j, "_", k)
  .tol <- list(atol = 1e-13, rtol = 1e-13, ssAtol = 1e-13, ssRtol = 1e-13, maxSS = 100000L)
  .lin <- "d/dt(cent) <- -exp(tcl)/exp(tv)*cent"
  .mm <- "d/dt(cent) <- -vm*cent/(km+cent)"
  .mk <- function(w, eqs, f, r) {
    paste0("cl <- exp(tcl); v <- exp(tv)\n", eqs, "\nf(cent) <- ", f, "\n", w, "(cent) <- ", r)
  }
  .p0 <- c(tcl = -1, tv = 1, tF = -0.3, trate = log(40), tdur = 0.2, eta.F = 0.2, eta.R = 0.15, vm = 20, km = 20)
  .obs <- c(0.35, 0.7, 1.4, 2.2, 4.3, 6.1, 8.3, 11.9, 13.1, 25.7)
  # the infusion's duration D of a case (rate(): F amt / R, dur(): D)
  .dur <- function(w, f, r, p) {
    .e <- as.list(p)
    if (w == "rate") eval(parse(text = f), .e) * 100 / eval(parse(text = r), .e) else eval(parse(text = r), .e)
  }
  # ratios: the interdose interval is D / ratio; NULL keeps ii = 12 (an infusion shorter than ii)
  .case <- function(w, ss, eqs, f, r, dirs, ratios = NULL, p = .p0) {
    .base <- .mk(w, eqs, f, r)
    .mj <- rxode2(.base, calcSens = dirs)
    .l <- strsplit(rxNorm(.mj), "\n", fixed = TRUE)[[1]]
    .l <- .l[startsWith(.l, "d/dt(rx__sens_")]
    .l <- gsub("rx__sens_(.+?)_BY_(.+?)__", "rx_as_\\1_\\2", .l, perl = TRUE)
    .h <- .rxAdjointDoseTangents(.base, dirs, .tan, "infusion")
    expect_null(.h$why)
    .m <- rxode2(paste(c(.h$lines, .base, .l), collapse = "\n"))
    .rate <- if (w == "rate") -1 else -2
    .D <- .dur(w, f, r, p)
    for (.ratio in if (is.null(ratios)) NA_real_ else ratios) {
      .ii <- if (is.na(.ratio)) 12 else unname(.D / .ratio)
      .ev <- et(amt = 100, cmt = "cent", rate = .rate, ii = .ii, ss = ss) |> et(.obs)
      .a <- as.data.frame(do.call(rxSolve, c(list(.m, p, .ev), .tol)))
      .b <- as.data.frame(do.call(rxSolve, c(list(.mj, p, .ev), .tol)))
      # the primary state is the model's own
      expect_equal(.a$cent, .b$cent, tolerance = 1e-8)
      for (.k in dirs) {
        expect_equal(
          .a[[.tan("cent", .k)]],
          .b[[paste0("rx__sens_cent_BY_", .k, "__")]],
          tolerance = 1e-8,
          info = paste(w, "ss =", ss, .k, "D / ii =", .ratio)
        )
      }
    }
  }
  for (.w in c("rate", "dur")) {
    for (.ss in 1:2) {
      test_that(paste("ss tangent of a window copy:", .w, "ss =", .ss), {
        .rr <- if (.w == "rate") {
          c("exp(trate+eta.R)", "exp(trate)", "exp(trate+eta.F)")
        } else {
          c("exp(tdur+eta.R)", "exp(tdur)", "exp(tdur+eta.F)")
        }
        # an eta in f() and another in rate() / dur(), f() only, the same eta in both, a linear and a saturable model
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[1], c("eta.F", "eta.R"))
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[2], "eta.F")
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[3], "eta.F")
        .case(.w, .ss, .lin, "exp(tF)", .rr[1], "eta.R")
        .case(.w, .ss, .mm, "exp(tF+eta.F)", .rr[1], c("eta.F", "eta.R"))
        .case(.w, .ss, .mm, "exp(tF+eta.F)", .rr[2], "eta.F")
      })
    }
  }

  # an infusion longer than ii: several infusions overlap at steady state (D = 1.5 ii, 3.2 ii and exactly 2 ii)
  .pM <- .p0
  .pM["vm"] <- 1000
  for (.w in c("rate", "dur")) {
    for (.ss in 1:2) {
      test_that(paste("ss tangent of a window copy, infusion longer than ii:", .w, "ss =", .ss), {
        .rr <- if (.w == "rate") {
          c("exp(trate+eta.R)", "exp(trate)", "exp(trate+eta.F)")
        } else {
          c("exp(tdur+eta.R)", "exp(tdur)", "exp(tdur+eta.F)")
        }
        .rt <- c(1.5, 3.2, 2)
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[1], c("eta.F", "eta.R"), .rt)
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[2], "eta.F", .rt)
        .case(.w, .ss, .lin, "exp(tF+eta.F)", .rr[3], "eta.F", .rt)
        .case(.w, .ss, .lin, "exp(tF)", .rr[1], "eta.R", .rt)
        .case(.w, .ss, .mm, "exp(tF+eta.F)", .rr[1], c("eta.F", "eta.R"), .rt, .pM)
        .case(.w, .ss, .mm, "exp(tF)", .rr[1], "eta.R", .rt, .pM)
      })
    }
  }
})
