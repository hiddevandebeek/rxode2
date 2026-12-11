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

  test_that("a modeled lag without the dose history, or the dose history without a lag, is solved", {
    .noHist <- sub("tad0\\(depot\\)", "1", .txt("tad0(depot)"))
    .a <- rxSolveAdjointRk4(.noHist, .ev1, params = .p, calcSens = names(.p), method = "dop853s")
    expect_true(all(is.finite(.a$rx__sens_center_BY_tlag__)))
    .noLag <- sub("\nalag\\(depot\\) <- exp\\(tlag\\)", "", .txt("tad0(depot)"))
    .a <- rxSolveAdjointRk4(.noLag, .ev1, params = .p[1:2], calcSens = names(.p)[1:2], method = "dop853s")
    expect_true(all(is.finite(.a$rx__sens_center_BY_k__)))
  })
})
