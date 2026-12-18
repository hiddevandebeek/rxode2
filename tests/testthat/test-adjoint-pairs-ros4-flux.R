rxTest({
  # The ros4 and radauiia5 step-record sweeps form the exact outer Hessian on a rational (Michaelis-Menten) flux. For ros4 the frozen stage
  # Jacobian's dependence on the step-start state enters the costate recursion of the pair solve (rk4sSpJyBar).  1 state,
  # an eta on vm; the sweep Hessian equals the finite-difference-of-gradient route.
  test_that("ros4 and radauiia5 sweep Hessians on a Michaelis-Menten flux equal the grid route", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2est")
    .mod <- function() {
      ini({
        tvm <- 2.3
        tv <- 2.3
        eta.vm ~ 0.1
        add.sd <- 0.5
      })
      model({
        vm <- exp(tvm + eta.vm)
        v <- exp(tv)
        d / dt(A) <- -vm * A / (20 + A)
        cp <- A / v
        cp ~ add(add.sd)
      })
    }
    set.seed(1)
    .d <- do.call(rbind, lapply(1:8, function(i) {
      .e <- as.data.frame(et(amt = 100, cmt = 1) |> et(c(0.37, 1.3, 2.9, 5.1)))
      .e$id <- i
      .e$dv <- NA_real_
      .w <- .e$evid == 0
      .e$dv[.w] <- 10 * exp(-0.1 * .e$time[.w]) * (1 + rnorm(sum(.w), 0, 0.1))
      .e$cmt <- ifelse(.e$evid == 1, 1, NA)
      .e[, c("id", "time", "amt", "evid", "cmt", "dv")]
    }))
    .hess <- function(.sweep, .method) {
      .G <- new.env()
      .G$H <- list()
      .ns <- asNamespace("nlmixr2est")
      .o <- get(".trustOuterCurvature", .ns)
      .un <- getFromNamespace("assignInNamespace", "utils")
      .un(
        ".trustOuterCurvature",
        function(control, ...) {
          .f <- control$hessian
          control$hessian <- function(...) {
            .r <- .f(...)
            .G$H[[length(.G$H) + 1L]] <- .r
            .r
          }
          .o(control, ...)
        },
        "nlmixr2est"
      )
      on.exit(.un(".trustOuterCurvature", .o, "nlmixr2est"))
      withr::local_options(nlmixr2est.outerHessianSweep = .sweep)
      .rc <- rxControl(method = .method, cores = 1L, atol = 1e-10, rtol = 1e-10)
      .ctl <- nlmixr2est::foceiControl(
        print = 0L, covMethod = "", calcTables = FALSE, rxControl = .rc, sigdig = 6L, fast = TRUE,
        adjointGrad = FALSE, outerOpt = "trust", maxOuterIterations = 1L
      )
      suppressWarnings(nlmixr2est::nlmixr2(.mod, .d, est = "focei", control = .ctl))
      .G$H[[length(.G$H)]]
    }
    for (.m in c("ros4", "radauiia5")) {
      .hs <- .hess(TRUE, .m)
      .hg <- .hess(FALSE, .m)
      expect_equal(.hs, .hg, tolerance = 1e-8, info = .m)
    }
  })
})
