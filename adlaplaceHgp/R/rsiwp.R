#' Random Slope Integrated Wiener Process Term
#'
#' @description Creates and manages random slope integrated Wiener process (RSIWP) model terms.
#' @name rsiwp-class
#' @docType class
#' @exportClass rsiwp
#'
#' @section Methods:
#' The following methods are available for `rsiwp` objects:
#' \describe{
#'   \item{\code{design(term, data)}}{Creates design matrix for RSIWP term}
#'   \item{\code{precision(term, data)}}{Creates precision matrix for RSIWP term}
#'   \item{\code{theta_info(term)}}{Extracts theta parameter information}
#'   \item{\code{beta_info(term, data)}}{Extracts beta parameter information}
#'   \item{\code{random_info(term, data)}}{Extracts random effects information}
#' }
NULL

setClass("rsiwp",
  representation = representation(
    mult = "character",
    ref_mult = "numeric"
  ),
  contains = "model_term",
  prototype = prototype(
    model_role = factor("random", levels = adlaplace::.model_role_levels),
    density = "random_diagonal",
    ad_kind = "random"
  )
)

# Register the coercion method properly
methods::setAs(
  "rsiwp", "iwp",
  function(from) {
    # Create a new iwp object with the same basic properties
    methods::new("iwp",
      name = from@name,
      formula = from@formula,
      knots = from@knots,
      ref_value = from@ref_value,
      p.order = from@p.order,
      lower = from@lower,
      upper = from@upper,
      parscale = from@parscale
    )
  }
)


#' Random Slope Integrated Wiener Process Term Constructor
#'
#' @description Creates a random slope integrated Wiener process (RSIWP) model term.
#' @name rsiwp
#' @param x Variable name.
#' @param mult Variable to multiply the IWP by.
#' @param p Order of the integrated Wiener process (default: 2).
#' @param ref_value Reference value for the basis.
#' @param ref_mult Reference value for the covariate.
#' @param knots Vector of knot locations.
#' @param init Initial values for theta parameters.
#' @param lower Lower bounds for theta parameters.
#' @param upper Upper bounds for theta parameters.
#' @param parscale Parameter scales for optimization.
#' @param log Whether theta is optimized on the log scale.
#' @param boundary_is_random Whether boundary should be treated as random.
#' @param include_poly Whether to include polynomial terms.
#' @param include_linear Whether to include a linear (fixed) term in \code{mult}.
#' @return A list containing the `rsiwp` term object and optionally polynomial terms.
#' @examples
#' dat <- data.frame(
#'   age = seq(0, 10, length.out = 40),
#'   exposure = seq(0.1, 1, length.out = 40)
#' )
#' knots <- c(0, 2.5, 5, 7.5, 10)
#'
#' # IWP in `age` whose effect scales with `exposure`
#' terms <- rsiwp(x = "age", mult = "exposure", knots = knots)
#' names(terms)
#'
#' dim(design(terms[[1]], dat))
#' dim(precision(terms[[1]], dat))
#' theta_info(terms[[1]])
#' @export
rsiwp <- function(
  x,
  mult,
  p = 2,
  ref_value = 0,
  ref_mult = 0,
  knots,
  init = NULL,
  lower = NULL,
  upper = NULL,
  parscale = NULL,
  log = TRUE,
  boundary_is_random = TRUE,
  include_poly = TRUE,
  include_linear = TRUE
) {
  # Check all arguments other than knots are length 1. knots must be length > 1
  if (length(x) != 1) stop("x must be a single variable name")
  if (length(p) != 1) stop("p must be a single value")
  if (length(ref_value) != 1) stop("ref_value must be a single value")
  if (length(ref_mult) != 1) stop("ref_mult must be a single value")
  if (is.null(init)) init <- .my_theta_init
  if (is.null(lower)) lower <- .my_theta_lower
  if (is.null(upper)) upper <- .my_theta_upper
  if (is.null(parscale)) parscale <- .my_theta_parscale
  if (length(init) != 1) stop("init must be a single value")
  if (length(lower) != 1) stop("lower must be a single value")
  if (length(upper) != 1) stop("upper must be a single value")
  if (length(parscale) != 1) stop("parscale must be a single value")
  if (length(log) != 1) stop("log must be a single value")
  if (length(knots) < 2) stop("knots must have length >= 2")
  if (length(boundary_is_random) != 1) stop("boundary_is_random must be a single value")
  if (length(include_poly) != 1) stop("include_poly must be a single value")

  the_f <- stats::as.formula(paste0("~ 0 + ", x), env = new.env())
  result <- list()

  ref_value <- adlaplace::ref_align(ref_value, knots)

  rsiwp_label <- paste(c(x, mult, "rsiwp"), collapse = "_")

  result[[rsiwp_label]] <- methods::new("rsiwp",
    name = x,
    label = rsiwp_label,
    mult = mult,
    formula = the_f,
    p.order = as.integer(p),
    ref_value = ref_value,
    ref_mult = ref_mult,
    knots = knots,
    init = init[1],
    lower = lower[1],
    upper = upper[1],
    parscale = parscale[1],
    log = log[1]
    # type is already set in prototype, no need to repeat
  )
  if (p == 1) {
    include_poly <- FALSE
  }
  if (include_poly) {
    if (boundary_is_random) {
      poly_name <- paste(c(x, "rsrpoly"), collapse = "_")
      result[[poly_name]] <- rsrpoly(
        x = x, mult = mult,
        p = p - 1,
        ref_value = ref_value, ref_mult = ref_mult
      )
    } else {
      poly_name <- paste(c(x, "rsfpoly"), collapse = "_")
      result[[poly_name]] <- rsfpoly(
        x = x, mult = mult,
        p = p - 1,
        ref_value = ref_value,
        ref_mult = ref_mult
      )
    }
  }

  if (include_linear) {
    result[[paste0(x, "_", mult, "_linear")]] <- adlaplace::fpoly(
      mult,
      p = 1, ref_value = ref_mult
    )
  }
  result
}
#' @describeIn rsiwp-class Creates design matrix for RSIWP term
#' @param term An rsiwp term object
#' @param data A data frame containing the term variable
#' @export
setMethod("design", "rsiwp", function(term, data) {
  design_iwp <- adlaplace::design(methods::as(term, "iwp"), data)

  mult_vec <- data[[term@mult]] - term@ref_mult
  result <- design_iwp * mult_vec

  knots_string <- gsub(".*_k", "", colnames(design_iwp))

  colnames(result) <- paste0(
    term@name, "_", term@mult,
    "_rsiwp_k", knots_string
  )
  result
})

#' @describeIn rsiwp-class Creates precision matrix for RSIWP term
#' @param term An rsiwp term object
#' @param data A data frame containing the term variable
#' @export
setMethod("precision", "rsiwp", function(term, data) {
  term_iwp <- methods::as(term, "iwp")
  result <- Matrix::Matrix(adlaplace::precision(term_iwp))

  knots_string <- formatC(
    seq.int(nrow(result)),
    width = ceiling(log10(nrow(result))),
    flag = "0"
  )

  dimnames(result) <- list(
    paste0(term@name, "_", term@mult, "_rsiwp_k", knots_string)
  )[c(1, 1)]
  result
})

#' @describeIn rsiwp-class Extracts theta parameter information for RSIWP term
#' @param term An rsiwp term object
#' @export
setMethod("theta_info", "rsiwp", function(term) {
  result <- data.frame(
    term = term@name, model = "rsiwp",
    label = term@label,
    init = term@init,
    lower = term@lower, upper = term@upper,
    parscale = term@parscale,
    model_role = term@model_role,
    log = term@log
  )
  return(result)
})

#' @describeIn rsiwp-class Extracts beta parameter information for RSIWP term
#' @param term An rsiwp term object
#' @param data A data frame containing the term variable (unused)
#' @export
setMethod("beta_info", "rsiwp", function(term, data) {
  NULL
})

#' @describeIn rsiwp-class Extracts random effects information for RSIWP term
#' @param term An rsiwp term object
#' @param data A data frame containing the term variable
#' @export
setMethod("random_info", "rsiwp", function(term, data) {
  basis <- seq(1, len = length(term@knots) - 1)

  result <- expand.grid(
    term = term@name,
    model = "rsiwp",
    label = term@label,
    by = NA,
    basis = basis,
    order = term@p.order,
    stringsAsFactors = FALSE
  )

  bnumPad <- formatC(result$basis,
    width = max(ceiling(c(1, log10(max(result$basis)))), na.rm = TRUE),
    flag = "0"
  )
  result$by_labels <- NA # iwp doesn't have by_labels
  result$gamma_label <- paste0(result$label, "_k", bnumPad)

  result
})
