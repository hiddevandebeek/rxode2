rxTest({
  # calcSens=/calcJac= regenerate the model: the dose-splitting and the
  # interpolation declarations are part of it
  .ode <- "d/dt(depot) <- -k * depot\nd/dt(central) <- -k2 * central"
  .p <- c(k = 0.5, k2 = 0.3)
  .solve <- function(m, p, ev) {
    rxSolve(m, p, ev, atol = 1e-12, rtol = 1e-12, ssAtol = 1e-12, ssRtol = 1e-12, returnType = "data.frame")
  }
  # sensitivities of the sensitivity model against central differences of the plain one
  .expectSens <- function(txt, ev) {
    .m <- rxode2(txt)
    .s <- .solve(rxode2(txt, calcSens = names(.p)), .p, ev)
    .b <- .solve(.m, .p, ev)
    expect_equal(.s$depot, .b$depot, tolerance = 1e-8)
    expect_equal(.s$central, .b$central, tolerance = 1e-8)
    expect_true(max(abs(.b$central)) > 1)
    for (.k in names(.p)) {
      .up <- .dn <- .p
      .up[.k] <- .up[.k] + 1e-5
      .dn[.k] <- .dn[.k] - 1e-5
      .u <- .solve(.m, .up, ev)
      .d <- .solve(.m, .dn, ev)
      for (.v in c("depot", "central")) {
        expect_equal(.s[[paste0("rx__sens_", .v, "_BY_", .k, "__")]], (.u[[.v]] - .d[[.v]]) / 2e-5, tolerance = 1e-6)
      }
    }
  }

  test_that("splitBolus() sensitivities", {
    .txt <- paste0("splitBolus(depot, depot, central)\n", .ode)
    for (.ss in 0:2) {
      .ev <- et(time = 0, amt = 50, cmt = "depot") |>
        et(time = 3, amt = 100, cmt = "depot", ss = .ss, ii = if (.ss == 0) 0 else 2) |>
        et(c(4, 6))
      .expectSens(.txt, .ev)
    }
  })

  test_that("splitInfusion() sensitivities", {
    .txt <- paste0("splitInfusion(depot, depot, central)\n", .ode)
    .expectSens(.txt, et(time = 3, amt = 100, rate = 40, cmt = "depot") |> et(c(0, 4, 8)))
  })

  test_that("the regenerated models declare what the model declared", {
    for (.decl in c(
      "splitBolus(depot,central)",
      "splitInfusion(depot,central)",
      "splitInfusionBolus(depot,central)",
      "splitBolusInfusion(depot,central)"
    )) {
      .txt <- paste0(.decl, "\nlocf(WT)\nnocb(AGE)\nd/dt(depot) <- -k * depot * WT * AGE\nd/dt(central) <- -k2 * central")
      .m <- rxode2(.txt)
      for (.m2 in list(
        rxode2(.txt, calcSens = "k"),
        rxode2(.txt, calcSens = "k", calcSens2 = "k"),
        rxode2(.txt, calcJac = TRUE)
      )) {
        expect_true(grepl(paste0(.decl, ";"), rxNorm(.m2), fixed = TRUE))
        expect_equal(rxModelVars(.m2)$interp[c("WT", "AGE")], rxModelVars(.m)$interp[c("WT", "AGE")])
      }
    }
  })
})
