# liblsodaadj: the recorded tape reproduces liblsoda's forward states (primal replay), and, with every step
# transposed as executed (RX_LSADJ_SELFCHECK=executed), the adjoint equals the forward-mode tangent of the same replay.
# RX_LSADJ_SELFCHECK=executed prints both numbers (stderr): "max|adjoint - discrete_forward_sens|" is the adjoint
# sensitivity against the replay's tangent, "primal_replay_err" the replayed states against liblsoda's.
.lsReplayNums <- function(txt, cs, p, ev, tol) {
  ex <- rxode2::.rxAdjointExpand(txt, cs)
  m <- rxode2::rxode2(ex$text)
  old <- Sys.getenv("RX_LSADJ_SELFCHECK", NA)
  Sys.setenv(RX_LSADJ_SELFCHECK = "executed")
  on.exit(if (is.na(old)) Sys.unsetenv("RX_LSADJ_SELFCHECK") else Sys.setenv(RX_LSADJ_SELFCHECK = old))
  msg <- utils::capture.output(
    a <- rxode2::rxSolve(m, ev, params = p, method = "liblsodaadj", cores = 1, atol = tol, rtol = tol),
    type = "message"
  )
  l <- grep("max\\|adjoint - discrete_forward_sens\\|", msg, value = TRUE)[1]
  num <- function(key) as.numeric(sub(paste0(".*", key, " = ([0-9.e+-]+).*"), "\\1", l))
  list(sens = num("discrete_forward_sens\\|"), primal = num("primal_replay_err"), ymax = max(abs(as.matrix(as.data.frame(a)[, ex$st]))))
}
test_that("liblsodaadj: the tape replays liblsoda's states and the adjoint is the tangent of the replay", {
  skip_on_cran()
  .stiff <- .lsReplayNums(
    "d/dt(depot) = -exp(lka)*depot\nd/dt(central) = exp(lka)*depot - exp(lcl - lv)*central",
    c("lka", "lcl", "lv"), c(lka = log(2000), lcl = log(3), lv = log(30)),
    et(amt = 320, cmt = "depot", ii = 6, addl = 1) |> et(c(0.5, 1, 2, 4, 6, 8, 12, 24)), 1e-8
  )
  expect_lt(.stiff$primal / 320, 1e-13)
  expect_lt(.stiff$sens / 320, 1e-12)
  .q2 <- .lsReplayNums(
    paste0(
      "d/dt(depot) = -exp(lka)*depot\n",
      "d/dt(central) = exp(lka)*depot - exp(lcl - lv)*central - exp(lk12)*central + exp(lk21)*periph\n",
      "d/dt(periph) = exp(lk12)*central - exp(lk21)*periph"
    ),
    c("lka", "lcl", "lv", "lk12", "lk21"),
    c(lka = log(1.3), lcl = log(2.5), lv = log(20), lk12 = log(0.4), lk21 = log(0.3)),
    et(amt = 100, cmt = "depot") |> et(amt = 60, cmt = "depot", time = 10) |> et(c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 16, 24)), 1e-8
  )
  expect_lt(.q2$primal / 100, 1e-13)
  expect_lt(.q2$sens / 100, 1e-12)
  .q4 <- .lsReplayNums(
    paste0(
      "d/dt(depot) = -exp(lka)*depot\n",
      "d/dt(central) = exp(lka)*depot - exp(lcl)*central/(exp(lkm) + central/exp(lv)) - exp(lk12)*central + exp(lk21)*periph\n",
      "d/dt(periph) = exp(lk12)*central - exp(lk21)*periph - exp(lk23)*periph + exp(lk32)*periph2\n",
      "d/dt(periph2) = exp(lk23)*periph - exp(lk32)*periph2"
    ),
    c("lka", "lcl", "lv", "lk12"),
    c(lka = log(1.3), lcl = log(2.5), lv = log(20), lk12 = log(0.4), lkm = log(5), lk21 = log(0.3), lk23 = log(0.2), lk32 = log(0.1)),
    et(amt = 100, cmt = "depot") |> et(amt = 60, cmt = "depot", time = 10) |> et(c(0.25, 0.5, 1, 2, 4, 6, 8, 12, 16, 24)), 1e-8
  )
  expect_lt(.q4$primal / 100, 1e-13)
  expect_lt(.q4$sens / 100, 1e-12)
})
