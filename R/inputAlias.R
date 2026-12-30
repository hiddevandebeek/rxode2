#' Variables of a model that are both an input and assigned
#'
#' `rxModelVars()$readFirst` without the string variables, whose levels the
#' parser takes from the assignments, and those that lead(), first() or last()
#' read: an assigned variable has no later record.
#'
#' @param mv model variables
#' @return character vector
#' @noRd
.rxInputAliasVars <- function(mv) {
  .v <- mv$readFirst
  if (length(.v) == 0L) {
    return(character(0))
  }
  .re <- "(?<![A-Za-z0-9_.])(lead0?|first|last)\\([^,)]*"
  .later <- unlist(regmatches(rxNorm(mv), gregexpr(.re, rxNorm(mv), perl = TRUE)))
  .later <- sub("^[^(]*\\(", "", .later)
  setdiff(.v, c(names(mv$strAssign), names(mv$strCmpParams), names(mv$lhsStr)[mv$lhsStr], .later))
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

#' The variables that the model itself starts from their input
#'
#' `wt <- wt/70`: `wt` is a parameter and an output.
#'
#' @param mv model variables
#' @return character vector
#' @noRd
.rxInputAliasGiven <- function(mv) {
  setdiff(intersect(.rxInputAliasVars(mv), intersect(mv$params, mv$lhs)), names(mv$ini))
}

#' Name the input of `wt <- wt/70` before the model is differentiated
#'
#' A generated model writes its lines in another order; with `wt=rx_in_wt/70`
#' it does not matter which of them reads the input after `wt` has changed.
#'
#' @param object model
#' @param calcSens parameters the next `rxS()` differentiates to, `NULL` for none
#' @return `object`, or the changed model's variables when it redefines an input
#' @noRd
.rxInputAliasSens <- function(object, calcSens = NULL) {
  .mv <- rxModelVars(object)
  # a variable the caller names as a parameter is an input
  .vars <- union(.rxInputAliasGiven(.mv), intersect(.rxInputAliasVars(.mv), calcSens))
  if (!is.null(calcSens)) {
    .rxSEstate$inputSym <- intersect(calcSens, c(.vars, .rxInputAliasIn(rxNorm(.mv))))
  }
  if (length(.vars) == 0L) object else rxModelVars(.rxInputAliasText(.mv, .vars))
}

#' Variables with a `rx_in_<name>` in a model
#'
#' @param x model text, or a quoted model
#' @return character vector of the names
#' @noRd
.rxInputAliasIn <- function(x) {
  .n <- if (is.character(x)) {
    unlist(regmatches(x, gregexpr("(?<![A-Za-z0-9_.])rx_in_[A-Za-z0-9_.]+", x, perl = TRUE)))
  } else {
    all.names(x)
  }
  unique(substring(.n[startsWith(.n, "rx_in_")], 7L))
}

#' Differentiate to the input of a redefined parameter
#'
#' In `tcl=exp(rx_in_tcl)` a sensitivity to `tcl` is one to the value that is
#' supplied: while such a model is loaded `rx_in_tcl` is the symbol `tcl`, since
#' every use of the assigned `tcl` is its expression.  `.rxInputAliasOut()` writes
#' the input's name again.
#'
#' @param env symengine environment
#' @param expr quoted model
#' @param mv model variables; its sensitivity states name their parameters
#' @return nothing; `env$..inputSym` has the names
#' @noRd
.rxInputAliasSym <- function(env, expr, mv) {
  .vars <- .rxInputAliasIn(expr)
  .sens <- vapply(.vars, function(.v) any(grepl(paste0("_BY_", .v, "_"), mv$sens, fixed = TRUE)), logical(1))
  env$..inputSym <- setdiff(.vars[.sens | .vars %in% .rxSEstate$inputSym], env$..laggedVars)
  .rxSEstate$inputSym <- NULL
  for (.v in env$..inputSym) {
    assign(paste0("rx_in_", .v), symengine::Symbol(.rxSEres(.v)), envir = env)
  }
}

#' Write `rx_in_<name>` where an expression means the input
#'
#' @param x expressions
#' @param vars `env$..inputSym` of the model the expressions come from
#' @return `x`
#' @noRd
.rxInputAliasExpr <- function(x, vars) {
  if (length(vars) == 0L) {
    return(x)
  }
  .re <- paste(gsub(".", "\\.", vars, fixed = TRUE), collapse = "|")
  gsub(paste0("(?<![A-Za-z0-9_.])(", .re, ")(?![A-Za-z0-9_.(])"), "rx_in_\\1", x, perl = TRUE)
}

#' The same for the right-hand sides of model lines
#'
#' @param text model lines
#' @inheritParams .rxInputAliasExpr
#' @return `text` as one string
#' @noRd
.rxInputAliasOut <- function(text, vars) {
  text <- paste(text, collapse = "\n")
  if (length(vars) == 0L) {
    return(text)
  }
  .lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  .w <- regexpr("[=~]", .lines)
  .has <- .w > 0L
  .lines[.has] <- paste0(
    substring(.lines[.has], 1L, .w[.has]),
    .rxInputAliasExpr(substring(.lines[.has], .w[.has] + 1L), vars)
  )
  paste(.lines, collapse = "\n")
}

# Is this argument of a solve the data?  `rxSolve()` takes the parameters and the
# events in either order.  A value in the parameters does not say whether the
# variable starts from it at every record or only at the first one
# (`if (cp > peak) peak <- cp` with `peak = 0`), so it is not used, with the
# warning of `rxReadFirstWarn()`.
.rxInputAliasData <- function(x) {
  if (is.rxEt(x) || inherits(x, "rxEtTran")) {
    return(x)
  }
  .n <- if (is.matrix(x)) colnames(x) else if (is.data.frame(x)) names(x)
  if (any(tolower(.n) %in% c("time", "evid"))) x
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
    "id",
    "time",
    "evid",
    "amt",
    "dv",
    "cmt",
    "ytype",
    "state",
    "var",
    "value",
    "dose",
    "ss",
    "rate",
    "dur",
    "addl",
    "ii",
    "mdv",
    "dvid",
    "cens",
    "limit",
    "method"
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
  if (inherits(object, "rxode2") && is.environment(object)) {
    # as the user wrote it: a generated sensitivity model has other lines
    .args <- get0(".inputAliasArgs", envir = object, inherits = FALSE)
    if (is.null(.args)) {
      return(object)
    }
    .mv <- rxModelVars(object)
  } else {
    .mv <- rxModelVars(object)
    .args <- list(mv = .mv)
  }
  .vars <- setdiff(.rxInputAliasVars(.args$mv), .rxInputAliasGiven(.args$mv))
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
    .text <- .rxInputAliasText(.args$mv, .vars)
    # without a compiler the solve goes on with a warning that the value is not used
    .ret <- tryCatch(do.call(rxode2, c(list(model = .text), .args[-1])), error = function(e) object)
    assign(.key, .ret, envir = .rxInputAliasCache)
  }
  .ret
}

#' Start the assigned variables of a ui model from the data
#'
#' For an estimation, which generates its models from the ui: a data column that
#' the model reads and assigns (`if (WT > 70) WT <- 70`) gets `WT <- rx_in_WT` on
#' top of the model, where `rx_in_WT` is the value in the data.
#'
#' @param ui rxode2 ui model
#' @param supplied names of the data columns
#' @return `ui`, changed when the data has such a column
#' @export
#' @keywords internal
.rxInputAliasUi <- function(ui, supplied) {
  .vars <- .rxSuppliedVars(.rxInputAliasVars(rxModelVars(ui)), supplied)
  if (length(.vars) == 0L) {
    return(ui)
  }
  .lines <- lapply(.vars, function(.v) call("<-", as.name(.v), as.name(paste0("rx_in_", .v))))
  suppressMessages(eval(bquote(model(ui, .(as.call(c(quote(`{`), .lines))), append = NA, auto = FALSE))))
}
