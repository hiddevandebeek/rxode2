rxTest({
  test_that("the log of an lnorm() prediction is flat where it is floored (nlmixr2est #2711)", {
    # what an lnorm() endpoint writes for rx_pred_
    .line <- .rxGetPredictionFTransform(NULL, list(dv = FALSE), 3)
    .s <- rxS(paste0("rx_pred_f_=a*exp(-ETA[1])\nrx_pred_=", deparse1(.line)))
    .p <- .s$rx_pred_
    .d <- symengine::D(.p, "ETA_1_")
    .m <- rxode2(paste0("a = am\nETA1 = 0\nval = ", gsub("ETA\\[1\\]", "ETA1", rxFromSE(.p)),
      "\nder = ", gsub("ETA\\[1\\]", "ETA1", rxFromSE(.d))))
    .r <- rxSolve(.m, data.frame(am = c(0, 2)), data.frame(time = 0), returnType = "data.frame")
    # the floored value, to the last bit, with derivative 0; log() and -1 above it
    expect_identical(.r$val[1], log(.Machine$double.eps))
    expect_equal(.r$val[2], log(2))
    expect_equal(.r$der, c(0, -1))
  })
})
