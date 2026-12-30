#' Variables of a model that are both an input and assigned
#'
#' `rxModelVars()$readFirst` without the string variables, whose levels the
#' parser takes from the assignments.
#'
#' @param mv model variables
#' @return character vector
#' @noRd
.rxInputAliasVars <- function(mv) {
  .v <- mv$readFirst
  if (length(.v) == 0L) {
    return(character(0))
  }
  setdiff(.v, c(names(mv$strAssign), names(mv$strCmpParams), names(mv$lhsStr)[mv$lhsStr]))
}

#' Start assigned variables from their input
#'
#' `if (wt > 70) wt <- 70` reads the `wt` that is supplied, so the model gets
#' `wt=rx_in_wt;` on top: `wt` is then an ordinary assigned variable that starts
#' from the input at every record.  The parser reports `rx_in_wt` as the
#' parameter `wt` (src/inputAlias.h).  The parameters keep their order.
#'
#' @param mv model variables
#' @param vars variables to start from their input
#' @return model text
#' @noRd
.rxInputAliasText <- function(mv, vars) {
  .txt <- rxNorm(mv)
  if (length(vars) == 0L) {
    return(.txt)
  }
  paste0(
    "param(",
    paste(unique(c(mv$params, vars)), collapse = ","),
    ");\n",
    paste0(vars, "=rx_in_", vars, ";\n", collapse = ""),
    .txt
  )
}

#' Names that a solve supplies
#'
#' @param ... parameters, event table and `iCov`, in any order
#' @return character vector
#' @noRd
.rxSuppliedNames <- function(...) {
  unique(unlist(lapply(list(...), function(.x) {
    if (is.rxEt(.x)) {
      .x <- as.data.frame(.x)
    }
    if (is.matrix(.x)) colnames(.x) else names(.x)
  })))
}

#' The model variables that supplied names stand for
#'
#' Matched as `etTrans()` matches a covariate: as written, lower or upper case.
#' The columns of an event table are never a covariate.
#'
#' @param vars model variables
#' @param supplied supplied names
#' @return the supplied ones of `vars`
#' @noRd
.rxSuppliedVars <- function(vars, supplied) {
  .own <- c(
    "id", "time", "evid", "amt", "dv", "cmt", "ytype", "state", "var", "value", "dose",
    "ss", "rate", "dur", "addl", "ii", "mdv", "dvid", "cens", "limit", "method"
  )
  supplied <- supplied[!(tolower(supplied) %in% .own)]
  intersect(vars, c(supplied, tolower(supplied), toupper(supplied)))
}

.rxInputAliasCache <- new.env(parent = emptyenv())

#' The model to solve when an assigned variable is also supplied
#'
#' Without a supplied value such a variable keeps its value from record to record
#' (`if (cp > peak) peak <- cp`) and the model is returned as it is.
#'
#' @param object model to solve
#' @param ... parameters, event table and `iCov` of the solve
#' @return `object`, or the model whose supplied variables start from the input
#' @noRd
.rxInputAlias <- function(object, ...) {
  if (inherits(object, "rxSolve")) {
    return(object)
  }
  .mv <- rxModelVars(object)
  .vars <- .rxInputAliasVars(.mv)
  # those that the plain model already starts from the input: wt <- wt/70
  .vars <- setdiff(.vars, setdiff(intersect(.mv$params, .mv$lhs), names(.mv$ini)))
  if (length(.vars) == 0L) {
    return(object)
  }
  .vars <- .rxSuppliedVars(.vars, .rxSuppliedNames(...))
  if (length(.vars) == 0L) {
    return(object)
  }
  .key <- paste(c(.mv$trans[["lib.name"]], .vars), collapse = " ")
  .ret <- .rxInputAliasCache[[.key]]
  if (is.null(.ret)) {
    .args <- if (inherits(object, "rxode2")) object$.inputAliasArgs else NULL
    if (is.null(.args)) {
      .args <- list(mv = .mv)
    }
    .text <- .rxInputAliasText(.args$mv, .vars)
    # without a compiler the solve goes on with a warning that the value is not used
    .ret <- tryCatch(do.call(rxode2, c(list(model = .text), .args[-1])), error = function(e) object)
    assign(.key, .ret, envir = .rxInputAliasCache)
  }
  .ret
}
