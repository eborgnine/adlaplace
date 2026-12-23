#' adlaplace: Laplace Approximations Using Automatic Differentiation
#'
#' Laplace-approximate maximum likelihood for hierarchical and latent
#' Gaussian models. Derivatives are computed with \pkg{CppAD} (through
#' \pkg{RCppAD}), and random-effect modes are found with a trust-region
#' optimizer. The documentation is organised in three layers; most users
#' only need the first.
#'
#' @section Everyday use:
#' Fit a model with one call to \code{\link{adlaplace}()}, using a formula
#' built from a response family and model terms, then inspect it with the
#' usual methods (\code{\link{adlaplace_fit-methods}}: \code{coef},
#' \code{vcov}, \code{confint}, \code{summary}, \code{predict}, \code{plot}).
#' \itemize{
#'   \item Response families: \code{\link{normal}}, \code{\link{pois}},
#'     \code{\link{binom}}, \code{\link{nbinom}}, \code{\link{nbinom_size}},
#'     \code{\link{gamma_response}}, \code{\link{dirichlet_multinom}}.
#'   \item Fixed effects: \code{\link{intercept}}, \code{\link{linear}},
#'     \code{\link{fpoly}}, \code{\link{sinusoids}}.
#'   \item Random effects: \code{\link{iid}}, \code{\link{iwp}},
#'     \code{\link{rpoly}}, \code{\link{biv_iid}}; priors on hyperparameters
#'     with \code{\link{prior}}, \code{\link{psd}} and
#'     \code{\link{psd_prior}}.
#'   \item Simulation and prediction: \code{\link{sim_fit}},
#'     \code{\link{sim_random}}, \code{\link{sim_iid}}.
#'   \item Diagnostics: \code{\link{influence_scores}},
#'     \code{\link{amip_set}}, \code{\link{aghq_ff}},
#'     \code{\link{deriv_scan_laplace}}.
#' }
#'
#' @section Step-by-step Laplace pipeline:
#' \code{adlaplace()} wraps a pipeline that can be run one stage at a time,
#' for example to reuse an AD tape, change the optimizer, or debug
#' derivatives: \code{\link{collect_terms}} and \code{\link{model_data}}
#' build the design, \code{\link{obs_groups}} partitions observations into
#' shards, \code{\link{ad_pack}} records the AD tapes,
#' \code{\link{log_lik_laplace}}, \code{\link{outer_fn}} and
#' \code{\link{outer_gr}} evaluate the Laplace objective, and
#' \code{\link{joint_log_dens}}, \code{\link{grad}} and
#' \code{\link{hessian}} (see \code{\link{adlaplace_cpp}}) evaluate the
#' joint density directly. The low-level handle is
#' \code{\link{ad_pack_ptr}}.
#'
#' @section Extending adlaplace:
#' New model terms and backend packages build on a small set of classes,
#' generics and helpers. These topics are exported but marked internal, so
#' they do not appear in the help index; follow the links below.
#' \itemize{
#'   \item Term classes and generics: \code{\link{model_term-class}},
#'     \code{\link{model-generics}} (\code{design}, \code{precision},
#'     \code{theta_info}, \code{beta_info}, \code{random_info},
#'     \code{elgm_matrix}, \code{observation_response},
#'     \code{extra_density}), and the role levels
#'     \code{\link{.model_role_levels}}.
#'   \item Grouped terms: \code{\link{by_group}}, \code{\link{add_by_levels}},
#'     \code{\link{group_index}}, \code{\link{scatter_by_group}},
#'     \code{\link{group_gamma_labels}}.
#'   \item AD handles: \code{\link{ad_pack-class}},
#'     \code{\link{ad_pack_ptr-class}}, \code{\link{hinv_trace_index}}.
#'   \item Design helpers: \code{\link{term_data_setup}},
#'     \code{\link{sinusoid_basis}}, \code{\link{strip_term_name}},
#'     \code{\link{ref_align}}.
#' }
#' Backend packages also include the C++ headers in
#' \code{inst/include/adlaplace}; see the \pkg{adlaplaceExample} package for
#' a complete worked backend.
#'
#' @seealso The vignettes, e.g. \code{vignette("adlaplace")}, and
#'   \url{https://github.com/eborgnine/adlaplace}.
"_PACKAGE"
