rxTest({
  # A covariate or parameter that the model assigns again: the twin gives every
  # value a name of its own and is the reference.
  withr::local_options(rxode2.useLinCmt = FALSE)
  d <- data.frame(
    id = rep(1:2, each = 5),
    time = rep(c(0, 1, 2.5, 4, 6), 2),
    amt = rep(c(100, 0, 0, 50, 0), 2),
    evid = rep(c(1, 0, 0, 1, 0), 2),
    cmt = "center",
    wt = c(1.5, 1.5, 2, 2, 2.5, 1.2, 1.9, 1.9, 1.4, 1.4),
    ht = c(1.2, 1.2, 1.2, 0.9, 0.9, 1, 1, 0.8, 1.3, 1.3)
  )
  p <- c(tcl = 1, tv = 1.2)
  solve0 <- function(txt, ..., data = d, par = p) {
    as.data.frame(rxSolve(rxode2(txt, ...), par, data, atol = 1e-10, rtol = 1e-10))
  }
  ode <- paste(
    "\ncl <- exp(tcl) * wt^0.75\nv <- exp(tv) * wt",
    "d/dt(center) <- -cl / v * center\ncp <- center / v",
    sep = "\n"
  )
  # the same equations with `new` in the place of wt
  twinOde <- function(new) gsub("\\bwt\\b", new, ode)
  models <- list(
    cap = list("if (wt > 1.7) {\nwt <- 1.7\n}", "w1 <- wt\nif (wt > 1.7) {\nw1 <- 1.7\n}", "w1"),
    twice = list("wt <- wt / 2\nwt <- wt * 3", "w1 <- wt / 2\nw2 <- w1 * 3", "w2"),
    both = list(
      "if (wt > 1.7) {\nwt <- wt / 2\n} else {\nwt <- wt * 2\n}",
      "if (wt > 1.7) {\nw1 <- wt / 2\n} else {\nw1 <- wt * 2\n}",
      "w1"
    ),
    part = list("if (ht > 1) {\nwt <- 3\n}", "w1 <- wt\nif (ht > 1) {\nw1 <- 3\n}", "w1"),
    constant = list("wt <- wt / 2\nif (wt < 0.8) {\nwt <- 5\n}", "w1 <- wt / 2\nif (w1 < 0.8) {\nw1 <- 5\n}", "w1"),
    once = list("wt <- wt / 2", "w1 <- wt / 2", "w1")
  )
  cols <- function(x) setdiff(names(x), c("wt", "w1", "w2", "ht"))

  test_that("an assigned variable starts from the input when the solve has one (#3212)", {
    for (n in names(models)) {
      m <- models[[n]]
      m1 <- paste0(m[[1]], ode)
      m2 <- paste0(m[[2]], twinOde(m[[3]]))
      a <- expect_no_warning(solve0(m1))
      b <- solve0(m2)
      expect_equal(a[cols(a)], b[cols(a)], info = n)
      expect_equal(a$wt, b[[m[[3]]]], info = n)
      # from iCov
      d0 <- d[names(d) != "wt"]
      ic <- data.frame(id = 1:2, wt = c(1.2, 2.2))
      expect_equal(
        rxSolve(rxode2(m1), p, d0, iCov = ic)$cp,
        rxSolve(rxode2(m2), p, d0, iCov = ic)$cp,
        info = n
      )
    }
  })

  test_that("a value in params does not restart a retained variable at every record", {
    # nothing tells whether it is the value of every record or only of the first:
    # not used, and the solve says so
    m <- rxode2("k <- 0.3 * kk\nd/dt(a) <- -a\nd/dt(b) <- a - k * b\nif (is.na(peak)) peak <- 0\nif (b > peak) peak <- b")
    ev <- et(amt = 100) |> et(c(0.5, 1, 2, 4, 8))
    s0 <- rxSolve(m, c(kk = 1), ev)
    expect_equal(s0$peak, cummax(s0$b))
    for (start in c(0, 40)) {
      expect_warning(s1 <- rxSolve(m, c(kk = 1, peak = start), ev), "supplied values not used", fixed = TRUE)
      expect_identical(s1$peak, s0$peak)
      expect_warning(s1 <- rxSolve(m, ev, c(kk = 1, peak = start)), "supplied values not used", fixed = TRUE)
      expect_identical(s1$peak, s0$peak)
    }
    m <- rxode2("if (wt > 1.7) {\nwt <- 1.7\n}\nd/dt(a) <- -0.1 * wt * kk * a")
    # here the value is used, and the constant of the `if` is not
    msg <- "assignment inside 'if' not used, since the variable is supplied: 'wt'"
    expect_warning(rxSolve(m, c(kk = 1, wt = 2), ev), msg, fixed = TRUE)
  })

  test_that("string variables and lead() are not covered: the solve says so", {
    m <- "nxt <- lead(wt)\nif (wt > 1.7) {\nwt <- 1.7\n}\nd/dt(center) <- -0.1 * wt * center"
    expect_warning(solve0(m), "not used, since the variable is supplied: 'wt'", fixed = TRUE)
    # lag() reads the value the model gave the variable at the previous record
    twin <- "w1 <- wt\nnxt <- lag(w1)\nif (wt > 1.7) {\nw1 <- 1.7\n}\nd/dt(center) <- -0.1 * w1 * center"
    expect_equal(expect_no_warning(solve0(sub("lead", "lag", m)))$nxt, solve0(twin)$nxt)
  })

  test_that("interpolation and the parameter's place are those of the input", {
    m <- models$twice
    for (i in c("locf", "nocb", "linear", "midpoint")) {
      f <- function(k, w) paste0(i, "(wt)\n", m[[k]], if (k == 1) ode else twinOde(m[[3]]))
      expect_equal(solve0(f(1))$cp, solve0(f(2))$cp, info = i)
    }
    mv <- rxModelVars("param(tcl, wt, tv)\nlinear(wt)\nwt=rx_in_wt\nwt=wt/70\ncl=tcl*wt*tv")
    expect_equal(mv$params, c("tcl", "wt", "tv"))
    expect_equal(as.character(mv$interp[["wt"]]), "linear")
    expect_equal(mv$lhs, c("wt", "cl"))
    # the normalized text means the same
    mv2 <- rxModelVars(rxNorm(mv))
    expect_equal(mv2[c("params", "lhs", "interp")], mv[c("params", "lhs", "interp")])
  })

  test_that("variables that keep their value are solved as before", {
    pk <- "\nd/dt(depot) <- -1.1 * depot\nd/dt(center) <- depot - 0.3 * center\ncp <- center\n"
    ev <- et(amt = 100, cmt = "depot") |> et(c(0.5, 1, 2, 4, 8)) |> et(id = 1:2)
    for (x in c(
      "if (is.na(peak)) peak <- 0\nif (cp > peak) peak <- cp",
      "if (is.na(peak)) peak <- 1e5\nif (cp < peak) peak <- cp",
      "if (is.na(peak)) peak <- 0\npeak <- peak + 1",
      "if (lag0(peak) == 0) peak <- 1 else peak <- 0"
    )) {
      m <- rxode2(paste0(pk, x))
      # the model itself, not a changed one
      expect_identical(.rxInputAlias(m, NULL, ev, NULL), m)
      expect_no_warning(s <- rxSolve(m, ev))
      if (grepl("cp > peak", x)) {
        expect_equal(s$peak, unlist(tapply(s$cp, s$id, cummax), use.names = FALSE))
      }
    }
  })

  test_that("sensitivity, Jacobian, pruned and adjoint models read the input (#3210)", {
    adj <- function(txt) {
      as.data.frame(rxSolveAdjointRk4(rxode2(txt), d, p, names(p), method = "dop853s", atol = 1e-10, rtol = 1e-10))
    }
    s2 <- "rx__sens_center_BY_tcl_BY_tv__"
    for (n in names(models)) {
      m <- models[[n]]
      m1 <- paste0(m[[1]], ode)
      m2 <- paste0(m[[2]], twinOde(m[[3]]))
      a <- solve0(m1, calcSens = names(p), calcSens2 = names(p))
      b <- solve0(m2, calcSens = names(p), calcSens2 = names(p))
      expect_true(all(c(s2, "rx__sens_center_BY_tcl__", "cp") %in% names(a)), info = n)
      expect_equal(a[cols(a)], b[cols(a)], tolerance = 1e-6, info = n)
      expect_equal(a$wt, b[[m[[3]]]], tolerance = 1e-6, info = n)
      a <- solve0(m1, calcJac = TRUE)
      expect_equal(a$cp, solve0(m2)$cp, tolerance = 1e-6, info = n)
      a <- adj(m1)
      b <- adj(m2)
      expect_true("rx__sens_center_BY_tcl__" %in% names(a), info = n)
      expect_equal(a[cols(a)], b[cols(a)], tolerance = 1e-6, info = n)
    }
  })

  test_that("a sensitivity to a redefined parameter is one to its input", {
    par <- "tcl <- exp(tcl)\ntv <- tv + 1\ntv <- tv * 0.9\nalag(center) <- 0.1 * tcl\nf(center) <- tv / 3"
    twin <- "t1 <- exp(tcl)\nv1 <- tv + 1\nv2 <- v1 * 0.9\nalag(center) <- 0.1 * t1\nf(center) <- v2 / 3"
    eq <- "\nd/dt(center) <- -%s * wt / %s * center\ncp <- center / %s + %s"
    m1 <- paste0(par, sprintf(eq, "tcl", "tv", "tv", "tcl"))
    m2 <- paste0(twin, sprintf(eq, "t1", "v2", "v2", "t1"))
    a <- solve0(m1, calcSens = names(p), calcSens2 = names(p))
    b <- solve0(m2, calcSens = names(p), calcSens2 = names(p))
    n <- grep("^(cp|center|rx__sens)", names(b), value = TRUE)
    expect_true(length(n) >= 8L)
    expect_equal(a[n], b[n], tolerance = 1e-6)
    expect_equal(a$tcl, b$t1)
    expect_equal(a$tv, b$v2)
  })

  test_that("mtime(), a final constant and param() keep their meaning", {
    eq <- "\nd/dt(center) <- -exp(tcl) / 20 * (1 + (t > ts)) * center\ncp <- center"
    a <- solve0(paste0("wt <- wt / 2\nmtime(ts) <- wt", eq), calcSens = "tcl")
    b <- solve0(paste0("w1 <- wt / 2\nmtime(ts) <- w1", eq), calcSens = "tcl")
    expect_equal(a[c("cp", "rx__sens_center_BY_tcl__")], b[c("cp", "rx__sens_center_BY_tcl__")], tolerance = 1e-6)
    a <- solve0("wt <- wt / 2\nk <- 0.1 * wt\nwt <- 5\nd/dt(center) <- -k * tcl * center", calcSens = "tcl")
    expect_equal(a$wt, rep(5, nrow(a)))
    m <- "param(ka, tcl)\nka <- 1\nka <- ka * tcl\nd/dt(center) <- -ka * center"
    expect_equal(solve0(m, calcSens = "tcl")$center, solve0(m)$center, tolerance = 1e-6)
  })

  test_that("rxPrune() tests the condition before a branch changes it", {
    m <- "s <- wt\nif (s > 1.7) {\ns <- s * 0.9\nk <- 2\n} else {\ns <- s * 1.1\nk <- 1\n}"
    m <- paste0(m, "\nd/dt(center) <- -0.1 * s * k * center")
    expect_equal(solve0(rxPrune(m))$center, solve0(m)$center)
    expect_identical(rxPrune(m), .rxPruneR(m))
    # a name of the model is not used for the copy
    m <- paste0("rx_if1_s <- 9\n", m, "\ny <- rx_if1_s")
    expect_equal(solve0(rxPrune(m))$y, rep(9, 6))
    # one assignment: no copy
    expect_false(grepl("rx_if", rxPrune("if (a > 70) {\nb <- a / 2\n}\ncl <- b"), fixed = TRUE))
  })
})
