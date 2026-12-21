#' Replace data-column names in hierarchical model terms
#'
#' \code{hiwp}, \code{rsiid}, and \code{rsiwp} methods for
#' \code{\link[adlaplace]{replace_vars}}. Rewrites data-column references
#' according to a named character map, including the \code{hiwp} grouping
#' factor, the \code{rsiid} grouping factor and exposure multiplier, and the
#' \code{rsiwp} exposure multiplier.
#'
#' @param x An \code{hiwp} or \code{rsiid} term.
#' @param map Named character vector: names are current column names, values
#'   are replacement column names. Names absent from \code{map} are left
#'   unchanged.
#' @return An object of the same class as \code{x}, with column references,
#'   labels, and formulas updated.
#' @seealso \code{\link[adlaplace]{replace_vars}}
#' @examples
#' term <- rsiid("site", mult = "dose")[[1]]
#' term@label
#' renamed <- replace_vars(term, c(dose = "dose_scaled"))
#' renamed@label
#' @name replace_vars-methods
#' @rdname replace_vars-methods
#' @include hiwp.R rsiid.R rsiwp.R
#' @importFrom adlaplace replace_vars
NULL

#' @rdname replace_vars-methods
#' @export
setMethod("replace_vars", "hiwp", function(x, map) {
  if (is.null(map) || !length(map)) {
    return(x)
  }
  map <- stats::setNames(as.character(map), names(map))
  x <- methods::callNextMethod(x, map)
  if (length(x@by@term)) {
    x@by@term <- vapply(
      x@by@term,
      function(nm) {
        if (nm %in% names(map)) as.character(map[[nm]]) else nm
      },
      character(1)
    )
  }
  x@label <- paste(c(x@name, "hiwp"), collapse = "_")
  x
})

#' @rdname replace_vars-methods
#' @export
setMethod("replace_vars", "rsiwp", function(x, map) {
  if (is.null(map) || !length(map)) {
    return(x)
  }
  map <- stats::setNames(as.character(map), names(map))
  x <- methods::callNextMethod(x, map)
  if (length(x@mult) && x@mult %in% names(map)) {
    x@mult <- as.character(map[[x@mult]])
  }
  x@label <- paste(c(x@name, x@mult, "rsiwp"), collapse = "_")
  x
})

#' @rdname replace_vars-methods
#' @export
setMethod("replace_vars", "rsiid", function(x, map) {
  if (is.null(map) || !length(map)) {
    return(x)
  }
  map <- stats::setNames(as.character(map), names(map))
  # Grouping factor lives in @name; exposure multiplier in @mult
  new_name <- if (x@name %in% names(map)) as.character(map[[x@name]]) else x@name
  new_mult <- if (length(x@mult) && x@mult %in% names(map)) {
    as.character(map[[x@mult]])
  } else {
    x@mult
  }
  x@name <- new_name
  x@mult <- new_mult
  x@label <- paste(c(new_name, new_mult, "rsiid"), collapse = "_")
  x@formula <- stats::as.formula(paste0("~ 0 + ", new_name), env = new.env())
  x
})
