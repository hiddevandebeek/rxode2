rxTest({
  d <- data.frame(time = 0:3, amt = c(100, 0, 0, 0), evid = c(1, 0, 0, 0), WT = c(60, 60, 80, 80))
  mod <- function(x) rxode2(paste0(x, "\nd/dt(center) <- -0.1 * center\nout <- WT"))
  readFirst <- function(x) rxModelVars(x)$readFirst
  notUsed <- "supplied values not used, since the model also assigns the variable: 'WT'"
  ifNotUsed <- "assignment inside 'if' not used, since the variable is supplied: 'WT'"

  test_that("variables the model may read before it assigns them are listed (#3212)", {
    expect_equal(readFirst("if (WT > 70) {WT <- 70}\nout <- WT"), "WT")
    expect_equal(readFirst("if (HT > 1) {WT <- 3}\nout <- WT"), "WT")
    expect_equal(readFirst("WT <- WT/70\nout <- WT"), "WT")
    expect_equal(readFirst("if (WT > 70) {WT <- WT*0.9}\nout <- WT"), "WT")
    expect_equal(readFirst("if (WT > 70) {WT <- WT/2} else {WT <- WT*2}"), "WT")
    expect_equal(readFirst("WT <- WT/2\nWT <- WT*3"), "WT")
    expect_equal(readFirst("WT <- WT/2\nWT <- 5"), "WT")
    expect_equal(readFirst("WT ~ WT/2\nWT ~ WT*3\nout <- WT"), "WT")
    expect_equal(readFirst("d/dt(d) <- -d\nif (is.na(pk)) pk <- 0\nif (d > pk) pk <- d"), "pk")
    expect_equal(readFirst("if (a > 1) {if (b > 1) {x <- a} else {x <- b}}\nout <- x"), "x")
    expect_equal(readFirst("if (lag0(fl) == 0) fl <- 1 else fl <- 0\nif (fl > 2) fl <- a"), character(0))
  })

  test_that("defaults and calculated variables are not listed", {
    # an input that only d/dt() reads above its definition
    expect_equal(readFirst("d/dt(a) <- -ka * a\nka <- exp(tka)"), character(0))
    expect_equal(readFirst("ka <- 1\nout <- ka"), character(0))
    expect_equal(readFirst("out <- ka\nka <- 1"), character(0))
    expect_equal(readFirst("ka <- 1\nka <- ka*WT\nout <- ka"), character(0))
    expect_equal(readFirst("if (a > 1) {x <- 1} else {x <- 2}\nout <- x"), character(0))
    expect_equal(readFirst("if (a > 1) {x <- a} else if (a > 0) {x <- 2} else {x <- 3}\nout <- x"), character(0))
    expect_equal(readFirst("x <- 0\nif (a > 1) {x <- 2}\nout <- x"), character(0))
    expect_equal(readFirst("if (lag0(fl) == 0) fl <- 1 else fl <- 0\nout <- fl"), character(0))
    expect_equal(readFirst("mtime(t1) <- 2\nif (t > t1) {x <- 1} else {x <- 2}\nout <- x"), character(0))
    expect_equal(readFirst("y <- lag(y, 1) + a\nout <- y"), character(0))
  })

  test_that("etTrans() warns about a value the model it is given does not use (#3212)", {
    # rxSolve() solves a model that starts from the value (test-input-alias.R)
    twice <- mod("WT <- WT/2\nWT <- WT*3")
    cap <- mod("if (WT > 70) {WT <- 70}")
    expect_warning(etTrans(d, twice), notUsed, fixed = TRUE)
    expect_warning(etTrans(setNames(d, c("time", "amt", "evid", "wt")), twice), notUsed, fixed = TRUE)
    expect_warning(etTrans(d, cap), ifNotUsed, fixed = TRUE)
    for (x in c("WT <- WT/70", "if (WT > 70) {WT <- WT*0.9}", "WT <- 5", "w <- WT\nif (WT > 70) {w <- 70}")) {
      expect_no_warning(etTrans(d, mod(x)))
    }
    expect_no_warning(etTrans(d[, 1:3], twice))
  })
})
