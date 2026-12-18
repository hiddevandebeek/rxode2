rxTest({
  test_that("a product substituted into a Subs(Derivative()) keeps its parentheses", {
    skip_if_not_installed("symengine")
    # d2/(dETA1 dETA2) of a linCmtB() concentration whose volume is
    # THETA * exp(ETA): the text read L/_xi_10 and the substitution printed it as
    # L/exp(ETA[2])*THETA[2] instead of L/(exp(ETA[2])*THETA[2])
    .txt <- paste0(
      "linCmtB(rx__PTR__,t,2,1,1,-1,-1,1,exp(ETA[1])*THETA[1],",
      "exp(ETA[2])*THETA[2],0,0,0,0,exp(ETA[3])*THETA[3])"
    )
    .se <- symengine::S(rxToSE(.txt))
    .d <- symengine::D(symengine::D(.se, symengine::S("ETA_1_")), symengine::S("ETA_2_"))
    .r <- rxFromSE(.d)
    expect_false(grepl(
      "-20,50,1,exp(ETA[1])*THETA[1],exp(ETA[2])*THETA[2],0,0,0,0,exp(ETA[3])*THETA[3])/exp(ETA[2])*THETA[2]",
      .r,
      fixed = TRUE
    ))
    expect_true(grepl("exp(ETA[3])*THETA[3])/(exp(ETA[2])*THETA[2])", .r, fixed = TRUE))
  })

  test_that("only a lower-precedence substitution is parenthesized", {
    .n <- rxode2:::.rxSubsNeedsParen
    expect_true(.n(quote(a / b), 3L, quote(c * d)))
    expect_true(.n(quote(a * b), 3L, quote(c + d)))
    expect_true(.n(quote(a - b), 3L, quote(c - d)))
    expect_true(.n(quote(a^b), 2L, quote(c * d)))
    expect_true(.n(quote(-b), 2L, quote(c + d)))
    expect_false(.n(quote(a - b), 2L, quote(c + d)))
    expect_false(.n(quote(a + b), 3L, quote(c * d)))
    expect_false(.n(quote(a * b), 3L, quote(c * d)))
    expect_true(.n(quote(a^b), 3L, quote(c * d)))
    expect_false(.n(quote(a^b), 3L, quote(c^d)))
    expect_false(.n(quote(f(b)), 2L, quote(c * d)))
  })
})
