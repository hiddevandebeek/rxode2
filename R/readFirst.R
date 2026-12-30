# The start value of a variable that the model assigns (#3212, #3210)
#
# In the models rxode2 generates (pruned, Jacobian, sensitivity, adjoint) every
# expression is written in the inputs of the model.  An input that the model also
# assigns, `if (wt > 70) wt <- 70`, has two values, so the generators write
# `rx_in_wt` for the one at the start of a record.  The parser knows the name and
# loads it (src/readFirst.h): from the data when they supply `wt`, else with the
# value `wt` kept.  The order of the generated lines then does not matter.

#' The names of the start values a model reads
#'
#' @param mv model variables
#' @return character vector, `rx_in_<name>`
#' @noRd
.rxStartNames <- function(mv) {
  .n <- mv$slhs
  .n[startsWith(.n, "rx_in_") & substring(.n, 7L) %in% c(mv$params, mv$lhs, mv$slhs)]
}

#' The inputs that a model assigns and that a solve has to supply
#'
#' @param mv model variables
#' @param tilde include the ones that only a `~` line assigns (`wt ~ wt/70`)?
#'   They are no outputs, so a model with `wt=rx_in_wt` on top is not for a solve.
#' @return character vector
#' @noRd
.rxStartOnce <- function(mv, tilde = FALSE) {
  .set <- mv$lhs
  if (tilde) {
    .lines <- strsplit(rxNorm(mv), "\n", fixed = TRUE)[[1L]]
    .set <- c(.set, sub("~.*$", "", grep("^[A-Za-z0-9_.]+~", .lines, value = TRUE)))
  }
  .set <- setdiff(intersect(mv$params, .set), c(names(mv$ini), names(mv$readFirst)))
  .rxStartRead(mv, .set)
}

#' The variables that a statement reads before, or while, the model assigns them
#'
#' `d/dt()` and the dosing properties take the definition below them
#' (`ka <- exp(tka)` after the equations), so what only they read is no input.
#'
#' @param mv model variables
#' @param vars names
#' @param any count every read, also in `d/dt()` and below an assignment?
#' @return the ones of `vars` that are read
#' @noRd
.rxStartRead <- function(mv, vars, any = FALSE) {
  if (length(vars) == 0L) {
    return(vars)
  }
  .ret <- .set <- character(0)
  .walk <- function(e) {
    .op <- if (is.call(e)) as.character(e[[1L]])[1L] else ""
    if (.op == "{") {
      for (.e in as.list(e)[-1L]) {
        .walk(.e)
      }
    } else if (.op %in% c("if", "while")) {
      .ret <<- union(.ret, setdiff(all.vars(e[[2L]]), .set))
      for (.e in as.list(e)[-(1:2)]) {
        .walk(.e)
      }
    } else if (.op %in% c("=", "<-", "~")) {
      .lhs <- e[[2L]]
      if (any || is.name(.lhs) || identical(.lhs[[1L]], quote(mtime))) {
        .ret <<- union(.ret, setdiff(all.vars(e[[3L]]), .set))
        if (!any) .set <<- union(.set, all.vars(.lhs))
      }
    }
  }
  .walk(parse(text = paste0("{", rxNorm(mv), "}"), keep.source = FALSE)[[1L]])
  intersect(vars, .ret)
}

#' Read the start values by name
#'
#' Puts `wt=rx_in_wt` on top of the model for each variable that it may read
#' before it assigns it.  An input that the model assigns once (`wt <- wt/70`) is
#' declared by `param()`, so it stays a required input.
#'
#' @param object model
#' @inheritParams .rxStartOnce
#' @return `object`, or the model variables with these lines
#' @noRd
.rxStartValues <- function(object, tilde = FALSE) {
  .mv <- rxModelVars(object)
  .opt <- names(.mv$readFirst)[.mv$readFirst > 0L | vapply(names(.mv$readFirst), .rxStartLagged, NA, mv = .mv)]
  .req <- .rxStartOnce(.mv, tilde)
  # (one that only the output shows is 0 in a pruned model until it is assigned)
  .opt <- .rxStartRead(.mv, .opt, any = TRUE)
  .done <- substring(.rxStartNames(.mv), 7L)
  .opt <- setdiff(.opt, .done)
  .req <- setdiff(.req, .done)
  if (length(.opt) + length(.req) == 0L) {
    return(object)
  }
  rxModelVars(paste0(
    if (length(.req) > 0L) paste0("param(", paste(.req, collapse = ","), ");\n"),
    paste0(c(.req, .opt), "=rx_in_", c(.req, .opt), ";\n", collapse = ""),
    rxNorm(.mv)
  ))
}

#' Take a variable as an input when a sensitivity to it is asked for
#'
#' @param object model
#' @param pars parameter names of the caller (`calcSens`), `TRUE` for all
#' @return `object`, or the model variables with a `param()` for the ones of
#'   `pars` that the model may read before it assigns them
#' @noRd
.rxStartDeclare <- function(object, pars) {
  if (!is.character(pars)) {
    return(object)
  }
  .mv <- rxModelVars(object)
  .in <- intersect(pars, names(.mv$readFirst)[.mv$readFirst > 0L])
  if (length(.in) == 0L) {
    return(object)
  }
  rxModelVars(paste0("param(", paste(.in, collapse = ","), ");\n", rxNorm(.mv)))
}

#' Generated lines for the end of a model
#'
#' They are written in the inputs of the model, but follow the lines that change
#' them, so they read `rx_in_wt` for `wt`.
#'
#' @param lines model lines
#' @param object the model they are added to
#' @return `lines`
#' @noRd
.rxStartLines <- function(lines, object) {
  .mv <- rxModelVars(object)
  for (.v in c(.rxStartOnce(.mv, TRUE), names(.mv$readFirst)[.mv$readFirst > 0L])) {
    .re <- paste0("(?<![A-Za-z0-9_.])", gsub(".", "\\.", .v, fixed = TRUE), "(?![A-Za-z0-9_.(])")
    .rhs <- gsub(.re, paste0("rx_in_", .v), sub("^[^=~]*[=~]", "", lines), perl = TRUE)
    lines <- paste0(sub("^([^=~]*[=~]).*$", "\\1", lines), .rhs)
  }
  lines
}

#' Is this an input that only lag() or diff() keeps from being used as one?
#'
#' `if (wt > 70) wt <- 70` with a `lag(wt)` reads the covariate's records; with
#' `wt=rx_in_wt` on top `wt` is a variable, whose lag() is the assigned value.
#'
#' @param var name in `mv$readFirst`
#' @param mv model variables
#' @return `TRUE` or `FALSE`
#' @noRd
.rxStartLagged <- function(var, mv) {
  .reads <- function(fun) {
    .re <- paste0("(?<![A-Za-z0-9_.])(", fun, ")\\(", gsub(".", "\\.", var, fixed = TRUE), "(?![A-Za-z0-9_.])")
    grepl(.re, rxNorm(mv), perl = TRUE)
  }
  var %in%
    mv$params &&
    !(var %in% c(names(mv$strAssign), names(mv$strCmpParams))) &&
    .reads("lag0?|diff0?") &&
    !.reads("lead0?|first|last")
}

#' Read the declared start values by name in a quoted model
#'
#' @param x quoted `{...}`, whose `param()` names its inputs
#' @return `x` with `wt=rx_in_wt` on top for each of these it also assigns
#' @noRd
.rxStartExpr <- function(x) {
  .is <- function(e, op) is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% op
  .decl <- unlist(lapply(as.list(x)[-1], function(e) if (.is(e, c("param", "params"))) all.vars(e)))
  if (length(.decl) == 0L) {
    return(x)
  }
  .assigned <- function(e) {
    if (.is(e, c("<-", "=", "~"))) {
      return(if (is.name(e[[2]])) as.character(e[[2]]))
    }
    if (.is(e, c("{", "if"))) unlist(lapply(as.list(e)[-1], .assigned))
  }
  .vars <- setdiff(intersect(.decl, .assigned(x)), sub("^rx_in_", "", grep("^rx_in_", all.names(x), value = TRUE)))
  .lines <- lapply(.vars, function(v) call("<-", as.name(v), as.name(paste0("rx_in_", v))))
  as.call(c(x[[1]], .lines, as.list(x)[-1]))
}

#' The names to differentiate to
#'
#' A sensitivity to `wt` is one to the value that is supplied, `rx_in_wt`.
#'
#' @param pars parameter names, or `NULL`
#' @param mv model variables, after [.rxStartValues()]
#' @return `pars` with `rx_in_<name>` where the model has it
#' @noRd
.rxStartSens <- function(pars, mv) {
  if (length(pars) == 0L) {
    return(pars)
  }
  .in <- paste0("rx_in_", pars)
  .w <- .in %in% .rxStartNames(mv)
  pars[.w] <- .in[.w]
  pars
}

#' Name the sensitivities after the parameter again
#'
#' @param text generated lines, with states like `rx__sens_center_BY_rx_in_wt__`
#' @return `text` with `rx__sens_center_BY_wt__`
#' @noRd
.rxStartOut <- function(text) {
  gsub("_(BY|dy)_rx_in_", "_\\1_", text)
}

#' A generated model with its inputs under their own names
#'
#' The event sensitivities differentiate to the parameters by name and their code
#' runs before any line of the model, where `wt` still has its start value.  So
#' `rx_in_wt` is written `wt` here, and the `wt` that is assigned `rx_set_wt`.
#'
#' @param object model, after [.rxStartValues()]
#' @return `object`, or model text
#' @noRd
.rxStartSwap <- function(object) {
  .mv <- rxModelVars(object)
  .vars <- substring(.rxStartNames(.mv), 7L)
  if (length(.vars) == 0L) {
    return(object)
  }
  .text <- gsub("(^|\n)param\\([^\n]*", "", rxNorm(.mv))
  .sub <- function(from, to, text) {
    .re <- paste0("(?<![A-Za-z0-9_.\"'])", gsub(".", "\\.", from, fixed = TRUE), "(?![A-Za-z0-9_.\"'])")
    gsub(.re, to, text, perl = TRUE)
  }
  for (.v in .vars) {
    .text <- .sub(paste0("rx_in_", .v), .v, .sub(.v, paste0("rx_set_", .v), .text))
  }
  .text
}

#' The parameter vector of a solve
#'
#' @param mv model variables
#' @return names: the parameters, then the variables that may start from the data
#' @noRd
.rxStartPars <- function(mv) {
  union(mv$params, names(mv$readFirst)[mv$readFirst > 0L])
}

#' Generated text for a model that has only the inputs
#'
#' @param text model lines that read `rx_in_wt`, but do not assign `wt`
#' @param mv model variables of the model they belong to
#' @return `text` that reads the parameter `wt`
#' @noRd
.rxStartInput <- function(text, mv) {
  for (.v in .rxStartNames(mv)) {
    .re <- paste0("(?<![A-Za-z0-9_.])", gsub(".", "\\.", .v, fixed = TRUE), "(?![A-Za-z0-9_.])")
    text <- gsub(.re, substring(.v, 7L), text, perl = TRUE)
  }
  text
}

#' Declare the inputs of a ui model that the data supply and the model assigns
#'
#' For an estimation, which generates its models from the ui and passes only the
#' covariates of the ui: a data column that the model may read before it assigns
#' it (`if (WT > 70) WT <- 70`) gets a `param(WT)` on top of the model, and so
#' does an input that is assigned once (`WT <- WT/70`).
#'
#' @param ui rxode2 ui model
#' @param supplied names of the data columns
#' @return `ui`, changed when the data has such a column
#' @export
#' @keywords internal
.rxDeclareInputs <- function(ui, supplied) {
  .mv <- rxModelVars(ui)
  .vars <- names(.mv$readFirst)[.mv$readFirst > 0L]
  .vars <- c(.vars, .rxStartOnce(.mv))
  .vars <- .vars[.vars %in% c(supplied, tolower(supplied), toupper(supplied))]
  if (length(.vars) == 0L) {
    return(ui)
  }
  .line <- as.call(c(quote(param), lapply(.vars, as.name)))
  suppressMessages(eval(bquote(model(ui, {
    .(.line)
  }, append = NA, auto = FALSE))))
}

#' Warn for supplied values that a solve does not combine with what the model assigns
#'
#' @param mv model variables
#' @param supplied the ones of `mv$readFirst` that are supplied and not used
#' @param start the ones that only a solve of this model starts from the data
#' @return nothing
#' @noRd
.rxReadFirstWarn <- function(mv, supplied, start = NULL) {
  if (length(supplied) + length(start) == 0L || isTRUE(.rxState$readFirstQuiet)) {
    return(invisible())
  }
  .rxState$readFirstGiven <- TRUE
  supplied <- sort(unique(supplied))
  # a parameter whose only assignment is a constant is no output
  .par <- supplied %in% setdiff(mv$params, mv$lhs)
  .q <- function(x) paste0("'", x, "'", collapse = ", ")
  .msg <- c(
    if (any(!.par)) {
      paste0(
        gettext("supplied values not used, since the model also assigns the variable: "),
        .q(supplied[!.par])
      )
    },
    if (any(.par)) {
      paste0(gettext("assigned constant not used, since the variable is supplied: "), .q(supplied[.par]))
    },
    if (length(start) > 0L) {
      paste0(
        gettext("supplied values may not be used by an estimation, since the model also assigns the variable: "),
        .q(unique(start))
      )
    },
    gettext(paste0(
      "write 'param(wt)' in the model if 'wt' is an input that starts from them at every record, ",
      "or assign the result to a new variable, like 'wt2 <- wt; if (wt > 70) wt2 <- 70'"
    ))
  )
  warning(paste(.msg, collapse = "\n"), call. = FALSE)
}

#' Evaluate without the warning of `.rxReadFirstWarn()`
#'
#' @param expr expression
#' @param quiet `FALSE` keeps the warning
#' @return value of `expr`
#' @noRd
.rxReadFirstQuiet <- function(expr, quiet = TRUE) {
  .old <- .rxState$readFirstQuiet
  on.exit(.rxState$readFirstQuiet <- .old)
  .rxState$readFirstQuiet <- quiet || isTRUE(.old)
  expr
}
