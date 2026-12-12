test_that("linCmtA() in the branches of ifelse() runs on every row (same as the blend form)", {
  skip_on_cran()
  .lc <- paste0("linCmtA(rx__PTR__,t,2,1,1,-1,1,rx_expr_1,rx_expr_0,0,0,0,0,rx_expr_2)")
  .pre <- paste0("param(tka,tcl,tv,WT);\nrx_expr_0~exp(tv);\nrx_expr_1~exp(tcl);\n",
                 "rx_expr_2~exp(tka);\n")
  .post <- ";\ncmt(cp);\ncmt(eff);\ndvid(3,4);\n"
  .tern <- rxode2(paste0(.pre, "rx_pred_=ifelse((CMT==4),5*", .lc, ",ifelse((CMT==3),700*", .lc,
                         "/WT,0))", .post))
  .blend <- rxode2(paste0(.pre, "rx_pred_=(CMT==4)*5*", .lc, "+(CMT==3)*700*", .lc, "/WT", .post))
  .d <- rbind(data.frame(id = 1, time = 0, evid = 1, amt = 320, cmt = 1, WT = 70),
              data.frame(id = 1, time = c(1, 2, 4), evid = 0, amt = 0, cmt = 3, WT = 70),
              data.frame(id = 1, time = c(1, 2, 4), evid = 0, amt = 0, cmt = 4, WT = 70))
  .d <- .d[order(.d$time, -.d$evid), ]
  .p <- c(tka = 0.4, tcl = 1, tv = 3.4)
  .s1 <- rxSolve(.tern, .d, .p, returnType = "data.frame")
  .s2 <- rxSolve(.blend, .d, .p, returnType = "data.frame")
  expect_true(all(.s2$rx_pred_ > 0))
  expect_equal(.s1$rx_pred_, .s2$rx_pred_)
})
