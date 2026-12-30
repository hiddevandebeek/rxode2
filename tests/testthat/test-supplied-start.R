rxTest({
  # The value a variable has at the start of a record is the supplied one when
  # the data or iCov have it, else the value it kept (#3212, #3210).  Each model
  # is compared with one that reads the input under another name (`<name>raw`)
  # and assigns `<name> <- <name>raw` first.
  ode <- "\nv <- exp(tv)\nd/dt(center) <- -exp(tcl)*WT/70/v*center\ncp <- center/v*(1 + WT/100)"
  p <- c(tcl = 1, tv = 1.2)
  d <- data.frame(
    id = 1,
    time = c(0, 0.5, 1.2, 2.3, 4, 5.5, 7.1),
    amt = c(100, 0, 0, 0, 50, 0, 0),
    evid = c(1, 0, 0, 0, 1, 0, 0),
    cmt = 1,
    WT = c(60, 60, 80, 80, 90, 65, 65),
    HT = c(1, 1.2, 1, 1.3, 1.3, 0.9, 1.2)
  )
  peak <- "k <- 0.3*kk\nd/dt(a) <- -a\nd/dt(b) <- a - k*b\nif (is.na(peak)) peak <- 0\nif (b > peak) peak <- b"
  ev <- et(amt = 100) |> et(c(0.5, 1, 2, 4, 8))
  solve <- function(...) as.data.frame(rxSolve(..., atol = 1e-10, rtol = 1e-10, returnType = "data.frame"))
  raw <- function(x, v = "WT") setNames(x, ifelse(names(x) == v, paste0(v, "raw"), names(x)))
  twin <- function(m, v = "WT") paste0(v, " <- ", v, "raw\n", m)
  same <- function(o, w, tol = 1e-5, skip = c("WT", "WTraw", "HT")) {
    k <- setdiff(names(w), skip)
    expect_true(all(k %in% names(o)))
    expect_equal(as.data.frame(o)[, k], as.data.frame(w)[, k], tolerance = tol)
  }

  test_that("a variable starts from the data in the plain solve", {
    for (x in c(
      "if (WT > 70) {WT <- 70}",
      "if (WT > 70) {WT <- 70} else {WT <- WT*1.1}",
      "WT <- WT/2\nWT <- WT*3",
      "if (WT > 70) {WT <- WT*0.9} else {WT <- WT*1.1}",
      "if (HT > 1.1) {WT <- 60}",
      "if (HT > 1.1) {WT <- 50*HT}",
      "WT <- WT*2\nif (WT > 140) {WT <- 140}",
      "if (WT > 70) {WT <- 70}\nWT <- WT*2",
      "if (HT > 1) {if (WT > 70) {WT <- 70}} else {WT <- 65}",
      "if (WT > 85) {WT <- 80} else if (WT > 70) {WT <- 70}",
      "WT <- WT/2\nw0 <- WT\nWT <- 5"
    )) {
      expect_no_warning(o <- solve(rxode2(paste0(x, ode)), p, d))
      same(o, solve(rxode2(twin(paste0(x, ode))), p, raw(d)))
    }
    m <- rxode2(paste0("WT ~ WT*2", ode))
    expect_no_warning(o <- solve(m, p, d))
    same(o, solve(rxode2(paste0("w ~ WT*2", gsub("WT", "w", ode))), p, d))
  })

  test_that("subjects in a group with different iCov are solved apart (1)", {
    m <- rxode2("WT <- WT*2\nWT <- WT + 1\nout <- WT\nd/dt(a) <- -k*WT*a")
    e <- et(amt = 100) |> et(1:3) |> et(id = 1:4)
    for (th in 1:2) {
      o <- solve(m, c(k = 0.01), e, iCov = data.frame(id = 1:4, WT = 1:4), cores = th)
      expect_equal(o$out, rep(c(3, 5, 7, 9), each = 3))
    }
  })

  test_that("a solved object solved again with other data (2)", {
    m <- rxode2("d/dt(a) <- -k*a\nif (is.na(peak)) peak <- 0\nif (a > peak) peak <- a")
    e0 <- as.data.frame(et(amt = 100) |> et(0:4))
    r <- suppressWarnings(rxSolve(m, c(k = 0.01), cbind(e0, peak = 0)))
    o <- suppressWarnings(rxSolve(r, e0, c(k = 0.01, peak = 0)))
    expect_equal(o$peak, rep(100, 5), tolerance = 1e-6)
  })

  test_that("adjoint solves follow the same rule (3)", {
    m <- rxode2(peak)
    f <- function(...) {
      suppressWarnings(as.data.frame(rxSolveAdjointRk4(m, ev, ..., calcSens = "kk", method = "dop853s")))
    }
    expect_equal(f(c(kk = 1, peak = 40))$b, solve(m, c(kk = 1), ev)$b, tolerance = 1e-5)
    expect_equal(f(c(kk = 1, peak = 400))$peak, solve(m, c(kk = 1), ev)$peak, tolerance = 1e-5)
    m <- rxode2("if (WT > 70) WT <- 70\nd/dt(a) <- -k*WT*a")
    e <- as.data.frame(et(amt = 100) |> et(1:2))
    e$id <- 1
    o <- as.data.frame(rxSolveAdjointRk4(
      m,
      e,
      c(k = 0.01),
      "k",
      method = "dop853s",
      iCov = data.frame(id = 1, WT = 50),
      atol = 1e-10,
      rtol = 1e-10
    ))
    expect_equal(o$a[1], 100 * exp(-0.5), tolerance = 1e-5)
    expect_equal(o$rx__sens_a_BY_k__[1], -5000 * exp(-0.5), tolerance = 1e-5)
  })

  test_that("the derivative with respect to an input that is also lagged (4)", {
    m <- "if (WT > 70) WT <- 70\nout <- WT\nd/dt(a) <- -k*WT*a\nprev <- lag0(WT)"
    e <- cbind(as.data.frame(et(amt = 100) |> et(1:2)), WT = 50)
    o <- solve(rxode2(m, calcSens = "WT"), c(k = 0.01), e)
    expect_equal(o$rx__sens_a_BY_WT__, -0.01 * (1:2) * 100 * exp(-0.5 * (1:2)), tolerance = 1e-5)
  })

  test_that("continuous adjoint: initial value, alag() and dur() (5)", {
    for (x in c("a(0) <- tl*k", "alag(a) <- tl", "dur(a) <- tl")) {
      m <- paste0("tl <- tl*2\n", x, "\nd/dt(a) <- -k*a")
      w <- paste0("tl2 <- tl*2\n", gsub("tl", "tl2", x), "\nd/dt(a) <- -k*a")
      e <- as.data.frame(et(amt = 100, rate = if (grepl("dur", x)) -2 else 0) |> et(1:4))
      f <- function(m) as.data.frame(rxSolveAdjoint(m, c(k = 0.2, tl = 0.2), e, calcSens = "k"))
      expect_equal(f(m)$rx__sens_a_BY_k__, f(w)$rx__sens_a_BY_k__, tolerance = 1e-5)
    }
  })

  test_that("a column supplies the parameter that takes it (6)", {
    m <- rxode2(paste0(peak, "\nraw <- PEAK"))
    e <- cbind(as.data.frame(ev), PEAK = 10)
    o <- solve(m, c(kk = 1), e)
    expect_equal(o$peak, solve(rxode2(peak), c(kk = 1), ev)$peak)
    expect_equal(o$raw, rep(10, 5))
  })

  test_that("an assignment that only the equations or a dosing property read (7)", {
    b <- "v <- exp(tv)\nd/dt(center) <- -exp(tcl)*%s/v*center\n%s\ncp <- center/v"
    for (a in c("if (HT > 1.1) {WT <- 60}", "if (HT > 1.1) {WT <- 50*HT}")) {
      for (x in list(
        c("WT/70", ""),
        c("1", "f(center) <- WT/70"),
        c("1", "alag(center) <- WT/700"),
        c("1", "center(0) <- WT/7"),
        c("1", "mtime(mt) <- WT/30"),
        c("1", "dur(center) <- WT/70")
      )) {
        m <- paste0(a, "\n", sprintf(b, x[1], x[2]))
        dd <- if (grepl("dur", x[2])) cbind(d, rate = ifelse(d$evid == 1, -2, 0)) else d
        for (cs in list(NULL, c("tcl", "tv"))) {
          same(solve(rxode2(m, calcSens = cs), p, dd), solve(rxode2(twin(m), calcSens = cs), p, raw(dd)))
        }
      }
    }
  })

  test_that("linCmt() parameters (8)", {
    e <- cbind(as.data.frame(et(amt = 100) |> et(1:3)), HT = c(1, 1, 0, 1), CL = 9)
    for (x in c("CL <- 1", "CL <- HT")) {
      m <- paste0("if (HT > 0) {", x, "}\nV <- 10\ncp <- linCmt()")
      o <- solve(rxode2(m), e)
      same(o, solve(rxode2(twin(m, "CL")), raw(e, "CL")), skip = c("CL", "CLraw", "HT"))
    }
  })

  test_that("a parameter table with an evid column is no event table (9)", {
    m <- rxode2("d/dt(a) <- -k*a\nif (is.na(peak)) peak <- 0\nif (a > peak) peak <- a")
    e <- as.data.frame(et(amt = 100) |> et(0:4))
    o <- suppressWarnings(rxSolve(m, data.frame(k = 0.01, peak = 0, evid = 1), e))
    expect_equal(o$peak, rep(100, 5), tolerance = 1e-6)
  })

  test_that("calcSens = TRUE leaves a retained variable alone (10)", {
    m <- "d/dt(a) <- -k*a\nif (is.na(peak)) peak <- 0\nif (a > peak) peak <- a"
    e <- as.data.frame(et(amt = 100) |> et(0:4))
    o <- solve(rxode2(m, calcSens = TRUE), c(k = 0.01), e)
    expect_equal(o$a, 100 * exp(-0.01 * 0:4), tolerance = 1e-6)
    expect_equal(o$rx__sens_a_BY_k__, -(0:4) * 100 * exp(-0.01 * 0:4), tolerance = 1e-6)
  })

  test_that("a condition with diff0() of the variable it changes (11)", {
    m <- "x <- WT\nif (diff0(x) == x) {x <- 0; flag <- 1} else {flag <- 0}\nd/dt(a) <- -k*a"
    e <- cbind(as.data.frame(et(amt = 100) |> et(1:4)), WT = c(0, 2, 3, 4, 5))
    expect_equal(solve(rxode2(m), c(k = 0.1), e)$flag, rep(1, 4))
    expect_equal(solve(rxode2(rxPrune(m)), c(k = 0.1), e)$flag, rep(1, 4))
  })

  test_that("a string with the name of the variable (12)", {
    m <- "k <- k*2\nif (group == \"k\") {out <- k} else {out <- 2*k}\nd/dt(a) <- -out*a"
    e <- as.data.frame(et(amt = 100) |> et(1:4))
    e$group <- c("k", "k", "k", "k", "rx_in_k")
    o <- solve(rxode2(m, calcSens = "k"), c(k = 0.1), e)
    expect_equal(o$a[1], 100 * exp(-0.2), tolerance = 1e-5)
    expect_equal(o$rx__sens_a_BY_k__[1], -200 * exp(-0.2), tolerance = 1e-5)
  })

  test_that("a parameter or comment with rx_in_ in it (13, 14)", {
    e <- as.data.frame(et(amt = 100) |> et(1:2))
    o <- solve(rxode2("out <- rx_in_wt + wt\nd/dt(a) <- -k*a"), c(k = 0.01, rx_in_wt = 8, wt = 2), e)
    expect_equal(o$out, c(10, 10))
    e <- cbind(as.data.frame(et(amt = 100) |> et(1:4)), wt = 0:4)
    m <- "linear(wt)\nout <- wt\nd/dt(a) <- -wt*a"
    for (x in c(" # rx_in_wt", " # myrx_in_wt", "")) {
      expect_equal(solve(rxode2(paste0(m, x)), e)$a[1], 100 * exp(-0.5), tolerance = 1e-5)
    }
  })

  test_that("a covariate named like an event column (15)", {
    e0 <- as.data.frame(et(amt = 100) |> et(1:2))
    e0$cmt <- 1
    for (v in c("VALUE", "dose", "YTYPE", "STATE", "var")) {
      e <- cbind(e0, setNames(data.frame(90), v))
      for (x in c("if (WT > 70) WT <- 70\n", "WT <- WT - 10\nWT <- WT - 10\n")) {
        m <- gsub("WT", v, paste0(x, "out <- WT\nd/dt(a) <- -k*WT*a"))
        expect_equal(solve(rxode2(m), c(k = 0.01), e)$out, c(70, 70))
      }
    }
  })

  test_that("the output has every name once (16)", {
    e <- cbind(as.data.frame(et(amt = 100) |> et(1:2)), WT = 90)
    for (x in c("if (WT > 70) WT <- 70", "WT <- WT/2\nWT <- WT*3")) {
      m <- rxode2(paste0(x, "\nout <- WT\nd/dt(a) <- -k*WT*a"))
      for (r in c("tibble", "data.frame", "rxSolve")) {
        o <- rxSolve(m, c(k = 0.01), e, addCov = TRUE, returnType = r)
        expect_false(anyDuplicated(names(o)) > 0)
        o <- rxSolve(m, c(k = 0.01), e, keep = "WT", returnType = r)
        expect_false(anyDuplicated(names(o)) > 0)
      }
    }
  })

  test_that("param() declares an input, also for a value in params", {
    m <- rxode2(paste0("param(WT)\nWT <- WT/2\nWT <- WT*3", ode))
    expect_equal(rxModelVars(m)$params[1], "WT")
    expect_length(rxModelVars(m)$readFirst, 0)
    expect_no_warning(o <- solve(m, c(p, WT = 80), d[, 1:5]))
    expect_equal(o$cp, solve(m, p, transform(d, WT = 80))$cp)
    # a default stays one
    m <- rxode2("param(ka, k)\nka <- 1\nka <- ka*k\nd/dt(a) <- -ka*a")
    expect_equal(solve(m, c(k = 0.5), et(amt = 100) |> et(1))$a, 100 * exp(-0.5), tolerance = 1e-5)
  })

  test_that("a suppressed line that changes an input counts at every record", {
    m <- rxode2("WT ~ WT*2\nout <- WT + 1")
    expect_equal(solve(m, c(WT = 1), data.frame(id = 1, time = 0:2, evid = 0))$out, c(3, 3, 3))
  })

  test_that("a variable without a parameter slot is interpolated and works in a mixture", {
    m <- paste0("WT <- WT/2\nWT <- WT*3", ode)
    for (i in c("locf", "nocb", "linear", "midpoint")) {
      same(
        solve(rxode2(m), p, d, covsInterpolation = i),
        solve(rxode2(twin(m)), p, raw(d), covsInterpolation = i)
      )
    }
    same(solve(rxode2(paste0("linear(WT)\n", m)), p, d), solve(rxode2(paste0("linear(WTraw)\n", twin(m))), p, raw(d)))
    m <- "p1 <- 0.4\ncl <- exp(tcl)*mix(1, p1, 2)\nWT <- WT/2\nWT <- WT*3\nd/dt(center) <- -cl*WT/900*center"
    dm <- rbind(transform(d, id = 1, mixest = 1), transform(d, id = 2, mixest = 2, WT = WT + 5))
    same(solve(rxode2(m), p, dm), solve(rxode2(twin(m)), p, raw(dm)))
  })

  test_that("a retained variable keeps its value in a sensitivity and a pruned model", {
    w <- solve(rxode2(peak), c(kk = 1), ev)
    for (m in list(rxode2(peak, calcSens = "kk"), rxode2(rxPrune(peak)))) {
      o <- solve(m, c(kk = 1), ev)
      expect_equal(o$peak, w$peak, tolerance = 1e-6)
      expect_equal(o$b, w$b, tolerance = 1e-6)
    }
  })

  test_that("a saved solve starts from the data again", {
    m <- rxode2(paste0("WT <- WT/2\nWT <- WT*3", ode))
    f <- tempfile(fileext = ".rxbin")
    w <- as.data.frame(rxSolve(m, p, d))
    rxSolve(m, p, d, serializeFile = f)
    expect_equal(as.data.frame(rxSolve(m, f))$cp, w$cp)
    unlink(f)
  })

  test_that("adjoint models of a default or an input that the model changes later", {
    k <- "\nd/dt(center) <- -exp(tcl)*%s/70*center\ncp <- center*%s"
    e <- et(amt = 100, cmt = "center") |> et(1:3)
    m <- paste0("WT <- 60\nWT <- WT*HT", sprintf(k, "WT", "WT"))
    w <- paste0("w <- 60*HT", sprintf(k, "w", "w"))
    f <- function(x) as.data.frame(rxSolveAdjointRk4(rxode2(x), e, c(tcl = -2, HT = 1.2), "tcl", method = "dop853s"))
    for (n in c("cp", "center", "rx__sens_center_BY_tcl__")) {
      expect_equal(f(m)[[n]], f(w)[[n]], tolerance = 1e-6)
    }
    m <- paste0("param(WT)\nWT <- WT/2\nc0 <- WT\nWT <- 5", sprintf(k, "WT", "c0"))
    w <- paste0("c0 <- WT/2\nw <- 5*HT/HT", sprintf(k, "w", "c0"))
    g <- function(x) suppressWarnings(rxSolveAdjoint(x, c(tcl = -2, WT = 80, HT = 1.2), e, "tcl"))
    expect_equal(g(m)$rx__sens_center_BY_tcl__, g(w)$rx__sens_center_BY_tcl__, tolerance = 1e-6)
  })

  test_that("a caller that walks the quoted model itself reads a declared input by name", {
    # as nlmixr2est does
    prune <- function(x) {
      .rxPrune(x, envir = list2env(list(.if = NULL, .ifCond = NULL, .ifElse = NULL, .def1 = NULL), new.env()))
    }
    x <- quote({
      param(WT)
      if (WT > 70) WT <- 70
      cl <- WT
    })
    m <- rxode2(prune(x))
    dd <- data.frame(id = 1, time = 1:3, evid = 0, WT = c(60, 80, 90))
    expect_equal(rxSolve(m, dd)$cl, c(60, 70, 70))
    # nothing is added without the declaration
    expect_false(grepl("rx_in_", prune(x[-2])))
  })

  test_that("a start value without its variable says what to write", {
    m <- rxode2("d/dt(a) <- -rx_in_WT*a")
    expect_error(suppressMessages(rxSolve(m, et(amt = 1) |> et(1))), "write 'param(WT)' in the model", fixed = TRUE)
  })

  test_that("d/dt() takes the definition below it", {
    start <- function(x) .rxStartOnce(rxModelVars(x))
    expect_equal(start("d/dt(a) <- -ka*a\nka <- exp(tka)"), character(0))
    expect_equal(start("d/dt(a) <- -a\nf(a) <- fa\nfa <- exp(tka)"), character(0))
    expect_equal(start("d/dt(a) <- -WT*a\nWT <- WT/2"), "WT")
    expect_equal(start("k <- WT\nd/dt(a) <- -k*a\nWT <- HT*2"), "WT")
    expect_equal(start("if (WT > 70) {k <- 1} else {k <- 2}\nWT <- HT*2"), "WT")
    expect_equal(start("d/dt(a) <- -a\nif (HT > 1) {WT <- WT*0.9}"), "WT")
    expect_false(grepl("rx_in_", rxNorm(rxGetModel("d/dt(a) <- -ka*a\nka <- exp(tka)", calcSens = "tka"))))
  })
})
