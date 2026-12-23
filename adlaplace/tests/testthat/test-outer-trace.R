simulate_trace_data <- function(n = 200L, n_re = 6L, re_sd = 0.4, seed = 11L) {
  set.seed(seed)
  g <- factor(sample(n_re, n, replace = TRUE))
  x <- rbinom(n, 1, 0.5)
  eta <- 0.5 + 0.4 * x + rnorm(n_re, sd = re_sd)[g]
  data.frame(y = rpois(n, exp(eta)), x = x, g = g)
}

fit_trace_model <- function(dat, hessian = FALSE, ...) {
  adlaplace(
    nbinom(y, lower = 1e-9, init = 0.15) ~ x + iid(g, init = 0.3),
    data = dat,
    config = list(num_shards = 5L),
    hessian = hessian,
    control = list(maxit = 100L),
    verbose = FALSE,
    ...
  )
}

test_that("outer_gr writes the trace only when a file is given", {
  dat <- simulate_trace_data(n = 80L, seed = 1L)
  md <- model_data(
    nbinom(y, lower = 1e-9, init = 0.15) ~ x + iid(g, init = 0.3),
    data = dat
  )
  config <- list(
    transform_theta = TRUE,
    obs_groups = obs_groups(md$term_data$A, num_shards = 5),
    verbose = FALSE
  )
  ap <- ad_pack(md, config)
  cache <- new.env(parent = emptyenv())
  x0 <- md$term_data$info$parameters$init
  before <- list.files(tempdir(), pattern = "adlaplace_outer_trace")
  outer_fn(x0, config, cache, ap)
  outer_gr(x0, config, cache, ap)
  expect_identical(
    list.files(tempdir(), pattern = "adlaplace_outer_trace"), before
  )

  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  val <- outer_fn(x0, config, cache, ap, trace_file = path)
  gr <- outer_gr(x0, config, cache, ap, trace_file = path)
  tr <- adlaplace:::.read_outer_trace(path, md$term_data$info$parameters$label)
  expect_equal(nrow(tr), 1L)
  expect_equal(tr$neg_log_lik, val)
  expect_equal(as.numeric(tr$parameters[1, ]), x0)
  expect_equal(as.numeric(tr$gradient[1, ]), gr)
})

test_that("penalty evaluations are not written to the trace", {
  dat <- simulate_trace_data(n = 80L, seed = 2L)
  md <- model_data(
    nbinom(y, lower = 1e-9, init = 0.15) ~ x + iid(g, init = 0.3),
    data = dat
  )
  config <- list(
    transform_theta = TRUE,
    obs_groups = obs_groups(md$term_data$A, num_shards = 5),
    verbose = FALSE
  )
  ap <- ad_pack(md, config)
  cache <- new.env(parent = emptyenv())
  x0 <- md$term_data$info$parameters$init
  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  outer_gr(x0, config, cache, ap, trace_file = path)
  local_mocked_bindings(
    inner_opt = function(...) stop("forced failure", call. = FALSE),
    .package = "adlaplace"
  )
  expect_warning(
    expect_warning(
      outer_gr(x0 + 10, config, cache, ap, trace_file = path),
      "retrying from gamma = 0"
    ),
    "large finite penalty"
  )
  expect_equal(length(readLines(path)), 1L)
})

test_that("adlaplace attaches the trace and manages the trace file", {
  dat <- simulate_trace_data()
  before <- list.files(tempdir(), pattern = "adlaplace_outer_trace")
  fit <- fit_trace_model(dat)
  expect_identical(
    list.files(tempdir(), pattern = "adlaplace_outer_trace"), before
  )
  tr <- fit$details$outer_trace
  expect_gt(nrow(tr), 2L)
  expect_equal(ncol(tr$parameters), nrow(fit$par_info))
  expect_equal(colnames(tr$gradient), fit$par_info$label)
  expect_true(all(is.finite(tr$neg_log_lik)))
  # The best recorded objective is the one at the estimate.
  expect_lte(min(tr$neg_log_lik), fit$details$neg_log_lik + 1e-6)

  path <- tempfile()
  on.exit(unlink(path), add = TRUE)
  writeLines("1 2 3", path)
  fit2 <- fit_trace_model(dat, trace_file = path)
  expect_true(file.exists(path))
  expect_equal(readLines(path)[1], "1 2 3")
  expect_equal(nrow(fit2$details$outer_trace), length(readLines(path)) - 1L)
})

test_that("hessian = FALSE never runs optimHess, including post-fit functions", {
  dat <- simulate_trace_data()
  local_mocked_bindings(
    optimHess = function(...) stop("optimHess must not run", call. = FALSE),
    .package = "stats"
  )
  fit <- fit_trace_model(dat, hessian = FALSE)
  expect_null(fit$details$vcov)
  n_rows <- nrow(fit$details$outer_trace)
  fit_h <- outer_hessian(fit)
  expect_identical(fit_h$details$hessian_source, "trace")
  expect_equal(nrow(fit_h$details$outer_trace), n_rows)
  expect_true(all(is.finite(fit_h$par_info$se_internal) |
    is.na(fit_h$par_info$se_internal)))
  expect_output(print(summary(fit_h)), "optimization trace")
  sc <- scan_outer(fit_h, max_directions = 2L, n_points = 4L)
  expect_s3_class(sc, "adlaplace_scan")
  rf <- refit_simplex(fit_h, scan = sc, maxit = 20L)
  expect_s3_class(rf, "adlaplace_fit")
})

test_that("the trace Hessian recovers a quadratic and matches optimHess", {
  set.seed(3)
  p <- 4L
  H <- crossprod(matrix(rnorm(p * p), p)) + diag(p)
  x_star <- rnorm(p)
  rows <- lapply(seq_len(30L), function(i) {
    x <- x_star + rnorm(p, sd = 0.5)
    c(0.5 * crossprod(x - x_star, H %*% (x - x_star)), x, H %*% (x - x_star))
  })
  m <- do.call(rbind, rows)
  trace <- data.frame(neg_log_lik = m[, 1])
  trace$parameters <- m[, 1 + seq_len(p)]
  trace$gradient <- m[, 1 + p + seq_len(p)]
  ref <- list(x = x_star, gradient = rep(0, p))
  est <- adlaplace:::.trace_hessian_estimate(trace, ref, rep(1, p), 2)
  # The small ridge shifts the estimate slightly.
  expect_equal(est$H, H, tolerance = 1e-4)

  dat <- simulate_trace_data(seed = 4L)
  fit_ref <- fit_trace_model(dat, hessian = TRUE)
  fit <- fit_trace_model(dat, hessian = FALSE)
  fit_h <- outer_hessian(fit)
  se_ref <- fit_ref$par_info$se_internal
  se_tr <- fit_h$par_info$se_internal
  expect_equal(se_tr, se_ref, tolerance = 0.25)
  expect_equal(
    fit_h$par_info$mle_internal, fit_ref$par_info$mle_internal,
    tolerance = 1e-8
  )
})

test_that("a flat direction gets NA standard errors", {
  set.seed(5)
  p <- 3L
  H <- diag(c(4, 2, 0))
  rows <- lapply(seq_len(30L), function(i) {
    x <- rnorm(p, sd = 0.5)
    c(0.5 * sum(c(4, 2, 0) * x^2), x, c(4, 2, 0) * x)
  })
  m <- do.call(rbind, rows)
  trace <- data.frame(neg_log_lik = m[, 1])
  trace$parameters <- m[, 1 + seq_len(p)]
  trace$gradient <- m[, 1 + p + seq_len(p)]
  colnames(trace$parameters) <- colnames(trace$gradient) <- c("a", "b", "flat")
  ref <- list(x = rep(0, p), gradient = rep(0, p))
  est <- adlaplace:::.trace_hessian_estimate(trace, ref, rep(1, p), 2)
  cls <- adlaplace:::.classify_directions(est)
  expect_equal(cls$status[3], "flat")
  expect_true(all(cls$status[1:2] == "ok"))
})

test_that("scan and simplex refit recover from a stalled log-SD", {
  dat <- simulate_trace_data(n = 300L, re_sd = 0.6, seed = 6L)
  good <- fit_trace_model(dat)
  stalled <- adlaplace(
    nbinom(y, lower = 1e-9, init = 0.15) ~ x +
      iid(g, init = 1e-6, lower = 1e-8),
    data = dat,
    config = list(num_shards = 5L),
    hessian = FALSE,
    control = list(maxit = 100L),
    verbose = FALSE
  )
  # Only meaningful if the small start really stalled.
  skip_if(
    stalled$par_info$mle[stalled$par_info$label == "g_iid"] >
      0.5 * good$par_info$mle[good$par_info$label == "g_iid"],
    "the small start did not stall"
  )
  sc <- scan_outer(stalled)
  expect_true(sc$improved)
  rf <- refit_simplex(stalled, scan = sc)
  expect_equal(
    rf$par_info$mle[rf$par_info$label == "g_iid"],
    good$par_info$mle[good$par_info$label == "g_iid"],
    tolerance = 0.05
  )
  expect_gt(as.numeric(logLik(rf)), as.numeric(logLik(stalled)))
})

test_that("a variance that is really zero is left alone", {
  dat <- simulate_trace_data(n = 300L, re_sd = 0, seed = 7L)
  fit <- fit_trace_model(dat)
  sc <- scan_outer(fit)
  rf <- refit_simplex(fit, scan = sc)
  expect_equal(
    rf$par_info$mle_internal, fit$par_info$mle_internal,
    tolerance = 1e-3
  )
})

test_that("directions = 'all' finishes a run stopped early", {
  dat <- simulate_trace_data(seed = 8L)
  full <- fit_trace_model(dat)
  short <- adlaplace(
    nbinom(y, lower = 1e-9, init = 0.15) ~ x + iid(g, init = 0.3),
    data = dat,
    config = list(num_shards = 5L),
    hessian = FALSE,
    control = list(maxit = 3L),
    verbose = FALSE
  )
  rf <- refit_simplex(short, directions = "all", maxit = 300L)
  expect_lte(
    abs(as.numeric(logLik(rf)) - as.numeric(logLik(full))),
    0.05
  )
})

test_that("refit_simplex works after a failed optimization", {
  dat <- simulate_trace_data(n = 80L, seed = 9L)
  calls <- 0L
  real_gr <- adlaplace::outer_gr
  local_mocked_bindings(
    outer_gr = function(x, ...) {
      calls <<- calls + 1L
      if (calls > 3L) {
        stop("forced outer failure", call. = FALSE)
      }
      real_gr(x, ...)
    },
    .package = "adlaplace"
  )
  fit <- suppressMessages(fit_trace_model(dat))
  local_mocked_bindings(outer_gr = real_gr, .package = "adlaplace")
  expect_null(fit$details$outer_opt)
  expect_gt(nrow(fit$details$outer_trace), 0L)
  rf <- suppressMessages(refit_simplex(fit, directions = "all", maxit = 100L))
  expect_s3_class(rf, "adlaplace_fit")
  expect_true(all(is.finite(rf$par_info$mle_internal)))
})
