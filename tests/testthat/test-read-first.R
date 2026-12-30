rxTest({
  d <- data.frame(time = 0:3, amt = c(100, 0, 0, 0), evid = c(1, 0, 0, 0), WT = c(60, 60, 80, 80))
  mod <- function(x) rxode2(paste0(x, "\nd/dt(center) <- -0.1 * center\nout <- WT"))
  readFirst <- function(x) names(which(rxModelVars(x)$readFirst > 0L))
  notUsedVars <- function(x) names(which(rxModelVars(x)$readFirst == 0L))
  notUsed <- "supplied values not used, since the model also assigns the variable: 'WT'"
  ifNotUsed <- "assigned constant not used, since the variable is supplied: 'WT'"

  test_that("variables the model may read before it assigns them are listed (#3212)", {
    expect_equal(readFirst("if (WT > 70) {WT <- 70}\nout <- WT"), "WT")
    expect_equal(readFirst("if (HT > 1) {WT <- 3}\nout <- WT"), "WT")
    expect_equal(readFirst("if (WT > 70) {WT <- WT/2} else {WT <- WT*2}"), "WT")
    expect_equal(readFirst("WT <- WT/2\nWT <- WT*3"), "WT")
    expect_equal(readFirst("WT <- WT/2\nWT <- 5"), "WT")
    expect_equal(readFirst("WT ~ WT/2\nWT ~ WT*3\nout <- WT"), "WT")
    expect_equal(readFirst("d/dt(d) <- -d\nif (is.na(pk)) pk <- 0\nif (d > pk) pk <- d"), "pk")
    expect_equal(readFirst("if (a > 1) {if (b > 1) {x <- a} else {x <- b}}\nout <- x"), "x")
    # read only through lag(), or only by the output at the end
    expect_equal(notUsedVars("if (lag0(fl) == 0) fl <- 1 else fl <- 0"), "fl")
    expect_equal(readFirst("if (a > 1) {x <- 1}"), "x")
    expect_equal(readFirst("if (a > 1) {x <- a}"), "x")
    # a constant that is changed later is no default
    expect_equal(notUsedVars("ka <- 1\nka <- ka*WT\nout <- ka"), "ka")
    # a string, and a constant that lag() reads as the covariate's
    expect_equal(notUsedVars("if (a > 1) {x <- \"m\"}\nif (x == \"m\") out <- 1"), "x")
    expect_equal(notUsedVars("if (WT > 70) {WT <- 70}\nout <- lag(WT)"), "WT")
  })

  test_that("a variable read only by the equations or the dosing properties is listed", {
    for (x in c(
      "d/dt(a) <- -WT*a",
      "d/dt(a) <- -a\nf(a) <- WT",
      "d/dt(a) <- -a\nalag(a) <- WT",
      "d/dt(a) <- -a\nrate(a) <- WT",
      "d/dt(a) <- -a\ndur(a) <- WT",
      "d/dt(a) <- -a\na(0) <- WT",
      "d/dt(a) <- -a\nmtime(m) <- WT"
    )) {
      expect_equal(readFirst(paste0("if (HT > 0) {WT <- 1}\n", x)), "WT")
      expect_equal(readFirst(paste0("if (HT > 0) {WT <- HT}\n", x)), "WT")
      expect_length(rxModelVars(paste0("WT <- WT/70\n", x))$readFirst, 0)
    }
    lin <- rxode2("if (HT > 0) {CL <- 1}\nV <- 10\ncp <- linCmt()")
    expect_equal(rxModelVars(lin)$readFirst, c(CL = 1L))
  })

  test_that("inputs, defaults and calculated variables are not listed", {
    expect_length(readFirst("WT <- WT/70\nout <- WT"), 0)
    expect_length(readFirst("if (WT > 70) {WT <- WT*0.9}\nout <- WT"), 0)
    expect_length(readFirst("ka <- 1\nout <- ka"), 0)
    expect_length(readFirst("out <- ka\nka <- 1"), 0)
    expect_length(readFirst("out <- ka\nka <- 1\nout2 <- ka"), 0)
    expect_length(readFirst("if (a > 1) {x <- 1} else {x <- 2}\nout <- x"), 0)
    expect_length(readFirst("if (a > 1) {x <- a} else if (a > 0) {x <- 2} else {x <- 3}\nout <- x"), 0)
    expect_length(readFirst("x <- 0\nif (a > 1) {x <- 2}\nout <- x"), 0)
    expect_length(readFirst("mtime(t1) <- 2\nif (t > t1) {x <- 1} else {x <- 2}\nout <- x"), 0)
    expect_equal(notUsedVars("y <- lag(y, 1) + a\nout <- y"), "y")
  })

  solveWarn <- function(...) {
    w <- character(0)
    withCallingHandlers(rxSolve(...), warning = function(e) {
      w <<- c(w, conditionMessage(e))
      invokeRestart("muffleWarning")
    })
    w
  }

  test_that("the value is the interpolation of a supplied covariate", {
    expect_equal(rxModelVars("linear(WT)\nif (WT > 70) {WT <- 70}\nout <- WT")$readFirst, c(WT = 2L))
    expect_equal(rxModelVars("nocb(WT)\nWT <- WT/2\nWT <- WT*3")$readFirst, c(WT = 4L))
  })

  test_that("a value in params gives one warning (#3212)", {
    # it can be the first value of a retained variable
    d0 <- cbind(id = 1, d[, 1:3])
    for (x in list(c(WT = 60), data.frame(WT = 60))) {
      w <- solveWarn(mod("WT <- WT/2\nWT <- WT*3"), x, d0)
      expect_length(w, 1)
      expect_match(w, notUsed, fixed = TRUE)
      expect_match(w, "write 'param(wt)' in the model", fixed = TRUE)
      w <- solveWarn(mod("if (WT > 70) {WT <- 70}"), x, d0)
      expect_length(w, 1)
      expect_match(w, ifNotUsed, fixed = TRUE)
    }
    # nothing supplied, or in the data or iCov
    for (x in c("WT <- WT/2\nWT <- WT*3", "if (WT > 70) {WT <- 70}")) {
      expect_length(solveWarn(mod(x), d0), 0)
      expect_length(solveWarn(mod(x), d), 0)
      expect_length(solveWarn(mod(x), d0, iCov = data.frame(id = 1, WT = 60)), 0)
    }
  })

  test_that("a supplied value that cannot be used gives one warning", {
    lagged <- mod("if (WT > 70) {WT <- 70}\nprev <- lag0(WT)")
    w <- solveWarn(lagged, d)
    expect_length(w, 1)
    expect_match(w, ifNotUsed, fixed = TRUE)
    # again for the next solve of the same table
    expect_length(solveWarn(lagged, d), 1)
  })

  # number of warnings about supplied values
  nWarn <- function(expr) {
    n <- 0L
    withCallingHandlers(suppressMessages(expr), warning = function(e) {
      n <<- n + grepl("not used, since|may not both be used", conditionMessage(e))
      invokeRestart("muffleWarning")
    })
    n
  }

  test_that("a continuous adjoint and a matrix exponential read the input at its value (#3210)", {
    ev <- et(amt = 100, cmt = "center") |> et(1:3)
    p <- c(tk = -2, WT = 80)
    m <- "%s\nk <- exp(tk)*%s/70\nd/dt(center) <- -k*center\ncp <- center*%s"
    grad <- function(x, f) f(.rxAdjointGradBuild(x, "tk", "center", ev), p, 1:3, c(50, 40, 30))
    d$cmt <- 1
    for (x in c("%s <- %s/2", "param(WT)\n%s <- %s/2\nWT <- WT*3")) {
      once <- sprintf(m, sprintf(x, "WT", "WT"), "WT", "WT")
      new <- sprintf(m, gsub("WT <- WT", "w <- w", sprintf(x, "w", "WT")), "w", "w")
      for (f in list(
        function(x) rxSolveAdjoint(x, p, ev, "tk")$rx__sens_center_BY_tk__,
        function(x) grad(x, .rxAdjointGradEvalC),
        function(x) grad(x, .rxAdjointGradEval),
        function(x) rxSolve(rxode2(x), p["tk"], d, method = "indLin")$cp
      )) {
        expect_equal(nWarn(o <- f(once)), 0L)
        expect_equal(o, suppressWarnings(f(new)), tolerance = 1e-6)
        expect_false(anyNA(o))
      }
    }
    # d/dt() above the assignment, and a suppressed line
    k <- function(v) sprintf("d/dt(center) <- -exp(tk)*%s/70*center", v)
    for (x in list(
      c(paste0(k("WT"), "\nWT <- WT/2\ncp <- center*WT"), paste0(k("WT"), "\nw <- WT/2\ncp <- center*w")),
      c(paste0("WT ~ WT*2\n", k("WT")), paste0("w <- WT*2\n", k("w")))
    )) {
      o <- lapply(x, function(m) rxSolveAdjoint(m, p, ev, "tk")$rx__sens_center_BY_tk__)
      expect_equal(o[[1]], o[[2]], tolerance = 1e-6)
      expect_false(anyNA(o[[1]]))
    }
  })

  test_that("an indLin() line assigns its own variable", {
    expect_length(readFirst("matExp()\nout <- WT\ncmt(a)\nk_a_output <- 0.1\nindLin(a) <- ka"), 0)
    expect_equal(
      readFirst("matExp()\nif (HT > 1) {ka <- 1}\ncmt(a)\nk_a_output <- 0.1\nindLin(a) <- ka"),
      "ka"
    )
  })

  test_that("one warning per solve, whatever was translated or supplied before", {
    m <- mod("if (WT > 70) {WT <- 70}\nprev <- lag0(WT)")
    d1 <- cbind(id = 1, d)
    set.seed(1)
    ht <- data.frame(id = 1, HT = 170)
    expect_equal(nWarn(rxSolve(m, d1, iCov = ht)), 1L)
    for (i in 1:3) {
      expect_equal(nWarn(rxSolve(m, d1)), 1L)
    }
    expect_equal(nWarn(etTrans(d1, m)), 1L)
    doses <- et(amt = 100, id = 1)
    doses$WT <- 80
    expect_equal(nWarn(rxSolve(m, doses, iCov = ht)), 1L)
    # in the data and in params
    for (x in c("if (WT > 70) {WT <- 70}\nprev <- lag0(WT)")) {
      expect_equal(nWarn(rxSolve(mod(x), c(WT = 60), d)), 1L)
    }
    # the column supplies wt
    expect_equal(nWarn(rxSolve(rxode2("if (x > 1) {WT <- 5}\nout <- WT\nd/dt(a) <- -wt*a"), c(x = 2), d)), 0L)
  })

  test_that("a translation for models of the caller warns when the input is not declared", {
    for (x in c("if (WT > 70) {WT <- 70}", "WT <- WT/2\nWT <- WT*3")) {
      expect_warning(etTrans(d, mod(x)), "may not be used by an estimation.*'WT'")
      expect_no_warning(etTrans(d[, 1:3], mod(x)))
      expect_no_warning(etTrans(d, mod(paste0("param(WT)\n", x))))
      expect_no_warning(rxSolve(mod(x), d))
    }
    expect_no_warning(etTrans(d, mod("WT <- WT/70")))
  })

  test_that("the warning as an error leaves the model free", {
    m <- rxode2("WT <- WT/2\nWT <- WT*3\nd/dt(center) <- -0.1 * center\nout <- WT # lock")
    op <- options(warn = 2)
    on.exit(options(op))
    expect_error(rxSolve(m, c(WT = 60), d[, 1:3]), "supplied values not used")
    options(op)
    f <- rxDll(m)
    suppressMessages(rxDelete(m))
    expect_false(file.exists(f))
  })

  test_that("a covariate changed once, a default and a new name give no warning", {
    for (x in c("WT <- WT/70", "WT <- 5", "w <- WT\nif (WT > 70) {w <- 70}")) {
      expect_no_warning(rxSolve(mod(x), d))
    }
  })
})
