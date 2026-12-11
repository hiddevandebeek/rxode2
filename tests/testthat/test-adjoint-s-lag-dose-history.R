rxTest({
  withr::local_options(rxode2.useLinCmt = FALSE)

  .txt <- function(x) {
    paste0("d/dt(depot) <- -ka*depot\nd/dt(center) <- ka*depot - k*(1 + 0.02*", x, ")*center\nalag(depot) <- exp(tlag)")
  }
  .p <- c(ka = 1.2, k = 0.2, tlag = log(2))
  .ob <- c(1.5, 5, 9.3, 14, 21)
  .ev1 <- et(amt = 100, cmt = "depot") |> et(.ob)
  .ev3 <- et(amt = 100, cmt = "depot") |>
    et(amt = 60, cmt = "depot", time = 8) |>
    et(amt = 80, cmt = "depot", time = 13) |>
    et(.ob)

  # central differences of the plain solve
  .fd <- function(txt, ev, p) {
    .m <- rxode2(txt)
    .s <- function(q) {
      as.data.frame(rxSolve(.m, ev, params = q, method = "dop853", atol = 1e-12, rtol = 1e-12))
    }
    .r <- list()
    for (.n in names(p)) {
      .h <- max(abs(p[[.n]]), 1) * 1e-4
      .u <- .d <- p
      .u[.n] <- .u[.n] + .h
      .d[.n] <- .d[.n] - .h
      .a <- .s(.u)
      .b <- .s(.d)
      for (.st in c("depot", "center")) {
        .r[[paste0("rx__sens_", .st, "_BY_", .n, "__")]] <- (.a[[.st]] - .b[[.st]]) / (2 * .h)
      }
    }
    .r
  }

  test_that("a modeled lag with a model that reads the dose history has exact sensitivities", {
    for (.x in c("tad0(depot)", "tlast0(depot)", "podo0(depot)")) {
      .ref <- .fd(.txt(.x), .ev3, .p)
      for (.m in c("dop853s", "ros4s", "rk4s", "radauiia5s")) {
        .a <- rxSolveAdjointRk4(
          .txt(.x),
          .ev3,
          params = .p,
          calcSens = names(.p),
          method = .m,
          atol = 1e-12,
          rtol = 1e-12
        )
        for (.n in names(.ref)) {
          expect_equal(.a[[.n]], .ref[[.n]], tolerance = 1e-4, info = paste(.m, .x, .n))
        }
      }
    }
  })

  # a lag (and an f()) that changes between doses is read at each dose's own record
  .fd2 <- function(txt, ev, p, ...) {
    .m <- rxode2(txt)
    .st <- rxStateOde(.m)
    .one <- function(h0) {
      .r <- list()
      for (.n in names(p)) {
        .h <- max(abs(p[[.n]]), 1) * h0
        .u <- .d <- p
        .u[.n] <- .u[.n] + .h
        .d[.n] <- .d[.n] - .h
        .s <- function(q) as.data.frame(rxSolve(.m, ev, params = q, method = "dop853", atol = 1e-12, rtol = 1e-12, ...))
        .a <- .s(.u)
        .b <- .s(.d)
        for (.x in .st) {
          .r[[paste0("rx__sens_", .x, "_BY_", .n, "__")]] <- (.a[[.x]] - .b[[.x]]) / (2 * .h)
        }
      }
      .r
    }
    .a <- .one(1e-4)
    .b <- .one(5e-5)
    for (.n in names(.a)) {
      .a[[.n]] <- (4 * .b[[.n]] - .a[[.n]]) / 3
    }
    .a
  }
  .base <- "d/dt(depot) <- -ka*depot\nd/dt(center) <- ka*depot - k*center\n"
  .two <- paste0(
    "d/dt(depot) <- -ka*depot\nd/dt(depot2) <- -0.7*ka*depot2\n",
    "d/dt(center) <- ka*depot + 0.7*ka*depot2 - k*center\n"
  )
  .wt <- function(ev) {
    .d <- as.data.frame(ev)
    .d$id <- 1
    .d$WT <- .d$time
    .d
  }
  .o <- c(0.37, 1.51, 2.93, 4.7, 6.3, 8.1, 9.7, 12.3)
  .e2 <- et(amt = 100, cmt = "depot") |> et(amt = 60, cmt = "depot", time = 5.2) |> et(.o)
  .pl <- c(ka = 1.2, k = 0.2, tlag = log(0.8))
  .cases <- list(
    wt = list(paste0(.base, "alag(depot) <- exp(tlag)*(1+0.1*WT)"), .wt(.e2), .pl),
    time = list(paste0(.base, "alag(depot) <- exp(tlag)*(1+0.05*t)"), .e2, .pl),
    two = list(
      paste0(.two, "alag(depot) <- exp(tlag)*(1+0.1*WT)\nalag(depot2) <- exp(tlag2)*(1+0.05*WT)"),
      .wt(
        et(amt = 100, cmt = "depot") |>
          et(amt = 70, cmt = "depot2") |>
          et(amt = 60, cmt = "depot", time = 5.2) |>
          et(amt = 40, cmt = "depot2", time = 5.2) |>
          et(.o)
      ),
      c(.pl, tlag2 = log(0.5))
    ),
    addl = list(
      paste0(.base, "alag(depot) <- exp(tlag)*(1+0.1*WT)"),
      .wt(et(amt = 100, cmt = "depot", ii = 4.1, addl = 2) |> et(.o)),
      .pl
    ),
    reorder = list(
      paste0(.base, "alag(depot) <- exp(tlag)*(2-1.5*WT)"),
      .wt(
        et(amt = 100, cmt = "depot") |>
          et(amt = 60, cmt = "depot", time = 0.5) |>
          et(c(0.33, 1.2, 1.91, 2.93, 4.7, 8.1))
      ),
      .pl
    ),
    f = list(
      paste0(.base, "alag(depot) <- exp(tlag)*(1+0.1*WT)\nf(depot) <- fb*(1+0.1*WT)"),
      .wt(.e2),
      c(.pl, fb = 0.9)
    ),
    tlast = list(
      paste0(
        "d/dt(depot) <- -ka*depot\nd/dt(center) <- ka*depot - k*(1 + 0.02*tlast0(depot))*center\n",
        "alag(depot) <- exp(tlag)*(1+0.1*WT)"
      ),
      .wt(.e2),
      .pl
    )
  )

  test_that("a lag and an f() that change between doses have exact sensitivities", {
    skip_on_cran()
    for (.cn in names(.cases)) {
      .c <- .cases[[.cn]]
      .ref <- .fd2(.c[[1]], .c[[2]], .c[[3]])
      for (.m in c("dop853s", "ros4s", "rk4s", "radauiia5s")) {
        .a <- rxSolveAdjointRk4(
          .c[[1]],
          .c[[2]],
          params = .c[[3]],
          calcSens = names(.c[[3]]),
          method = .m,
          atol = 1e-12,
          rtol = 1e-12
        )
        for (.n in names(.ref)) {
          # absolute, scaled by the column (a column that is zero by structure only carries the reference's noise)
          expect_lt(max(abs(.a[[.n]] - .ref[[.n]])) / max(abs(.ref[[.n]]), 1e-2), 1e-7, label = paste(.cn, .m, .n))
        }
      }
    }
  })

  test_that("a modeled lag without the dose history, or the dose history without a lag, is solved", {
    .noHist <- sub("tad0\\(depot\\)", "1", .txt("tad0(depot)"))
    .a <- rxSolveAdjointRk4(.noHist, .ev1, params = .p, calcSens = names(.p), method = "dop853s")
    expect_true(all(is.finite(.a$rx__sens_center_BY_tlag__)))
    .noLag <- sub("\nalag\\(depot\\) <- exp\\(tlag\\)", "", .txt("tad0(depot)"))
    .a <- rxSolveAdjointRk4(.noLag, .ev1, params = .p[1:2], calcSens = names(.p)[1:2], method = "dop853s")
    expect_true(all(is.finite(.a$rx__sens_center_BY_k__)))
  })
})
