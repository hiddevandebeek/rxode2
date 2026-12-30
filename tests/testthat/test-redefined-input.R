rxTest({
  # A covariate or parameter that the model assigns again (`wt <- wt / 70`): every
  # line reads the value at its position.  The twin gives each value its own name.
  withr::local_options(rxode2.useLinCmt = FALSE)

  .d <- data.frame(
    time = c(0, 1, 2.5, 4),
    amt = c(100, 0, 0, 0),
    evid = c(1, 0, 0, 0),
    cmt = "center",
    wt = c(1.5, 1.5, 2, 2),
    ht = c(1.2, 1.2, 1.2, 0.9)
  )
  .p <- c(tcl = 1, tv = 1.2)
  .solve <- function(txt, ...) {
    as.data.frame(rxSolve(rxode2(txt, ...), .p, .d, atol = 1e-10, rtol = 1e-10))
  }
  # `model` against `twin`; `last`: name of the redefined variable's last value
  .same <- function(model, twin, last, ..., tol = 1e-6) {
    .a <- .solve(model, ...)
    .b <- .solve(twin, ...)
    .n <- setdiff(intersect(names(.a), names(.b)), c("wt", "ht", "tcl", "tv"))
    expect_true("cp" %in% .n)
    expect_equal(.a[.n], .b[.n], tolerance = tol)
    for (.v in names(last)) {
      expect_equal(.a[[.v]], .b[[last[[.v]]]], tolerance = tol)
    }
  }
  .ode <- "\nd/dt(center) <- -cl / v * center\ncp <- center / v"
  .models <- list(
    "used twice" = list(
      paste0("wt <- wt / 70\ncl <- exp(tcl) * wt\nv <- exp(tv) * wt", .ode),
      paste0("w1 <- wt / 70\ncl <- exp(tcl) * w1\nv <- exp(tv) * w1", .ode),
      c(wt = "w1")
    ),
    "from a calculated variable, after d/dt()" = list(
      paste0("cl <- exp(tcl) * wt\nv <- exp(tv)", .ode, "\nwt <- wt * cp * 0.1\ncp2 <- cp + wt"),
      paste0("cl <- exp(tcl) * wt\nv <- exp(tv)", .ode, "\nw1 <- wt * cp * 0.1\ncp2 <- cp + w1"),
      c(wt = "w1")
    ),
    "a parameter" = list(
      "tcl <- exp(tcl)\ntv <- exp(tv)\nd/dt(center) <- -tcl / tv * center\ncp <- center / tv",
      "t1 <- exp(tcl)\nt2 <- exp(tv)\nd/dt(center) <- -t1 / t2 * center\ncp <- center / t2",
      c(tcl = "t1", tv = "t2")
    ),
    "two inputs that read each other" = list(
      paste0("cl <- exp(tcl) * wt\nv <- exp(tv)", .ode, "\nht <- ht * wt\nwt <- wt * ht\ncp2 <- cp * wt + ht"),
      paste0("cl <- exp(tcl) * wt\nv <- exp(tv)", .ode, "\nh1 <- ht * wt\nw1 <- wt * h1\ncp2 <- cp * w1 + h1"),
      c(wt = "w1", ht = "h1")
    ),
    "in one branch" = list(
      paste0(
        "if (ht > 1) {\nwt <- wt * 2\nk <- 1.5\n}else{\nk <- 1\n}\ncl <- exp(tcl) * wt * k\nv <- exp(tv) * wt",
        .ode
      ),
      paste0(
        "w1 <- wt\nif (ht > 1) {\nw1 <- wt * 2\nk <- 1.5\n}else{\nk <- 1\n}\n",
        "cl <- exp(tcl) * w1 * k\nv <- exp(tv) * w1",
        .ode
      ),
      c(wt = "w1")
    ),
    "the branch changes what the condition tests" = list(
      paste0(
        "if (wt > 1.7) {\nwt <- wt / 2\nk <- 1.5\n}else{\nk <- 1\n}\ncl <- exp(tcl) * wt * k\nv <- exp(tv) * wt",
        .ode
      ),
      paste0(
        "w1 <- wt\nif (wt > 1.7) {\nw1 <- wt / 2\nk <- 1.5\n}else{\nk <- 1\n}\n",
        "cl <- exp(tcl) * w1 * k\nv <- exp(tv) * w1",
        .ode
      ),
      c(wt = "w1")
    )
  )

  test_that("a redefined input is read at its position (calcSens, calcJac, rxPrune)", {
    for (.n in names(.models)) {
      .m <- .models[[.n]]
      # the twin's plain solve is the reference for the predictions
      expect_equal(.solve(.m[[1]], calcSens = names(.p))$cp, .solve(.m[[2]])$cp, tolerance = 1e-6, info = .n)
      .same(.m[[1]], .m[[2]], .m[[3]], calcSens = names(.p))
      .same(.m[[1]], .m[[2]], .m[[3]], calcSens = names(.p), calcJac = TRUE)
      expect_equal(.solve(rxPrune(.m[[1]]))$cp, .solve(.m[[2]])$cp, tolerance = 1e-6, info = .n)
    }
  })

  test_that("a redefined input keeps its value in second order and in the adjoint models", {
    .m <- .models[["used twice"]]
    .same(.m[[1]], .m[[2]], .m[[3]], calcSens = names(.p), calcSens2 = names(.p))
    .adj <- function(txt) {
      as.data.frame(rxSolveAdjointRk4(rxode2(txt), .d, .p, names(.p), method = "dop853s", atol = 1e-10, rtol = 1e-10))
    }
    for (.n in c("used twice", "from a calculated variable, after d/dt()", "two inputs that read each other")) {
      .m <- .models[[.n]]
      .a <- .adj(.m[[1]])
      .b <- .adj(.m[[2]])
      .c <- setdiff(intersect(names(.a), names(.b)), c("wt", "ht"))
      expect_true("cp" %in% .c)
      expect_equal(.a[.c], .b[.c], tolerance = 1e-6, info = .n)
      for (.v in names(.m[[3]])) {
        expect_equal(.a[[.v]], .b[[.m[[3]][[.v]]]], tolerance = 1e-6, info = .n)
      }
    }
  })

  test_that("d/dt() takes a definition written below it", {
    .s <- rxS("d/dt(center) <- -ke * center\nke <- exp(tcl)")
    expect_equal(.s$..ddt, "d/dt(center)=-center*exp(tcl)")
  })

  test_that("the lines that overwrite an input come last", {
    expect_equal(.rxLhsInputsLast(c("a=b", "wt=wt/70", "cl=wt"), "wt"), c("a=b", "cl=wt", "wt=wt/70"))
    # nothing reads it afterwards: unchanged
    expect_equal(.rxLhsInputsLast(c("cl=wt", "wt=wt/70", "a=b"), "wt"), c("cl=wt", "wt=wt/70", "a=b"))
    expect_equal(
      .rxLhsInputsLast(c("ht=ht*wt", "wt=wt*ht", "cp=ht"), c("ht", "wt")),
      c("rx_new_ht~ht*wt", "cp=ht", "wt=wt*ht", "ht=rx_new_ht")
    )
    expect_null(.rxLhsInputsLast(NULL, "wt"))
  })

  test_that("the C and R rxPrune() walkers agree on redefined inputs", {
    for (.m in .models) {
      expect_identical(rxPrune(.m[[1]]), .rxPruneR(.m[[1]]))
    }
    # one assignment: the condition is not copied
    expect_false(grepl("rx_if", rxPrune("if (wt > 70) {\nwt <- wt / 2\n}\ncl <- wt"), fixed = TRUE))
  })
})
