rxTest({
  testthat::skip_if_not(
    exists(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE) &&
      "adjEvents" %in% get(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"))(),
    "rxode2lincmt without the event records of the costate sweep"
  )
  # The linCmt() costate-sweep driver over every kind of event record: the gradient of S = sum_o w_o cp(t_o) over the
  # slots and the bioavailabilities of the depot (fd) and central (fc) compartments against central differences.
  .mod <- function(ncmt) {
    suppressWarnings(rxode2(paste(
      "f(depot) <- fd",
      "f(central) <- fc",
      sprintf("cp=linCmtB(rx__PTR__, t, 1, %d, 1, -1, -1, 1, cl, v, q, vp, q2, vp2, ka)", ncmt),
      sep = "\n"
    )))
  }
  .full <- c(cl = 2.1, v = 21, q = 3.3, vp = 43, q2 = 0.9, vp2 = 61, ka = 1.3, fd = 0.8, fc = 0.9)
  .ev <- function(...) {
    d <- data.frame(id = 1L, ...)
    for (n in c("amt", "rate")) if (is.null(d[[n]])) d[[n]] <- 0
    d
  }
  .check <- function(ncmt, ev) {
    m <- .mod(ncmt)
    slots <- c("cl", "v", if (ncmt >= 2) c("q", "vp"), if (ncmt >= 3) c("q2", "vp2"), "ka")
    wrt <- c(slots, "fd", "fc")
    nSlot <- length(slots)
    ncs <- length(wrt)
    dose <- ev[ev$evid %in% c(1L, 4L, 5L, 6L) | ev$cmt < 0, ]
    nObs <- sum(ev$evid == 0L)
    w <- sin(seq_len(nObs)) + 1.3
    dA <- dD <- matrix(0, nrow(dose), ncs)
    for (j in seq_len(nrow(dose))) {
      col <- match(c("fd", "fc", "")[min(abs(dose$cmt[j]), 3L)], wrt)
      if (is.na(col) || dose$evid[j] == 6L) next
      if (dose$rate[j] > 0) dD[j, col] <- dose$amt[j] / dose$rate[j] else dA[j, col] <- dose$amt[j]
    }
    spec <- list(
      th = unname(.full[slots]), geo = c(ncmt, 1, 1, ncs, 0), wPred = w,
      dslot = as.vector(t(cbind(diag(nSlot), 0, 0))), dA = as.vector(t(dA)), dDur = as.vector(t(dD)),
      lane = integer(0), wLane = numeric(0)
    )
    r <- rxode2:::.rxLinCmtAdjGrad(m, .full, ev, spec)
    expect_equal(r$why, 0L, info = r$msg)
    S <- function(p) sum(w * rxSolve(m, p, ev, cores = 1L, returnType = "data.frame")$cp)
    fd <- vapply(wrt, function(n) {
      h <- 1e-5 * .full[[n]]
      p <- m2 <- .full
      p[n] <- p[n] + h
      m2[n] <- m2[n] - h
      (S(p) - S(m2)) / (2 * h)
    }, numeric(1))
    # open: a multiply factor is F amt, and the driver gets no derivative of it, so fc is not compared there
    cmp <- wrt != "fc" | !any(ev$evid == 6L)
    expect_equal(r$grad[cmp], unname(fd)[cmp], tolerance = 1e-6, label = paste("gradient, ncmt", ncmt))
  }
  .cases <- list(
    "reset (EVID 3)" = .ev(
      time = c(0, 1, 3, 5, 6, 9), evid = c(1L, 0L, 3L, 0L, 1L, 0L), cmt = c(1L, 2L, 1L, 2L, 1L, 2L),
      amt = c(100, 0, 0, 0, 80, 0)
    ),
    "reset and dose (EVID 4)" = .ev(
      time = c(0, 1, 3, 5, 9), evid = c(1L, 0L, 4L, 0L, 0L), cmt = c(1L, 2L, 1L, 2L, 2L), amt = c(100, 0, 80, 0, 0)
    ),
    "reset ending an infusion" = .ev(
      time = c(0, 1, 3, 5, 6, 9), evid = c(1L, 0L, 3L, 0L, 1L, 0L), cmt = c(2L, 2L, 2L, 2L, 2L, 2L),
      amt = c(100, 0, 0, 0, 60, 0), rate = c(10, 0, 0, 0, 30, 0)
    ),
    "replace (EVID 5)" = .ev(
      time = c(0, 1, 3, 5, 9), evid = c(1L, 0L, 5L, 0L, 0L), cmt = c(1L, 2L, 2L, 2L, 2L), amt = c(100, 0, 40, 0, 0)
    ),
    "multiply (EVID 6)" = .ev(
      time = c(0, 1, 3, 5, 9), evid = c(1L, 0L, 6L, 0L, 0L), cmt = c(1L, 2L, 2L, 2L, 2L), amt = c(100, 0, 0.4, 0, 0)
    ),
    "overlapping central infusions" = .ev(
      time = c(0, 1, 2, 4, 7, 12, 20), evid = c(1L, 0L, 1L, 0L, 0L, 0L, 0L), cmt = c(2L, 2L, 2L, 2L, 2L, 2L, 2L),
      amt = c(100, 0, 60, 0, 0, 0, 0), rate = c(10, 0, 30, 0, 0, 0, 0)
    ),
    "back-to-back infusions" = .ev(
      time = c(0, 1, 5, 7, 12), evid = c(1L, 0L, 1L, 0L, 0L), cmt = c(2L, 2L, 2L, 2L, 2L),
      amt = c(50, 0, 60, 0, 0), rate = c(10, 0, 30, 0, 0)
    )
  )
  for (nm in names(.cases)) {
    test_that(paste("linCmt adjoint driver:", nm), {
      for (ncmt in 1:3) .check(ncmt, .cases[[nm]])
    })
  }
  test_that("linCmt adjoint driver: a bolus into a peripheral compartment", {
    ev <- .ev(
      time = c(0, 1, 3, 5, 9), evid = c(1L, 0L, 1L, 0L, 0L), cmt = c(1L, 2L, 3L, 2L, 2L), amt = c(100, 0, 70, 0, 0)
    )
    for (ncmt in 2:3) .check(ncmt, ev)
  })
})
