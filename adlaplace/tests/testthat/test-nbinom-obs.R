library(adlaplace)
library(Matrix)

nbinom_joint_logdens <- function(y, eta, s, obs_density, extra_density) {
  n <- length(y)
  X <- Matrix::Matrix(eta, ncol = 1L)
  A <- Matrix::sparseMatrix(
    i = integer(0),
    j = integer(0),
    dims = c(n, 1L)
  )
  config <- list(
    beta = 1,
    gamma = 0,
    theta = log(s),
    transform_theta = TRUE,
    verbose = FALSE
  )
  model <- test_ad_data(
    y = y,
    A = A,
    X = X,
    config = config,
    theta_local_row = 0L
  )
  obs_ptr <- adlaplace::ad_pack_ptr(
    as_shard(model, "observations", obs_density),
    config
  )
  extra_ptr <- adlaplace::ad_pack_ptr(
    as_shard(model, "parameters", extra_density),
    config
  )
  x <- c(config$beta, config$gamma, config$theta)
  adlaplace::joint_log_dens(obs_ptr, x, negative = FALSE) +
    adlaplace::joint_log_dens(extra_ptr, x, negative = FALSE)
}

nbinom_fixture <- function() {
  y <- c(0, 1, 2, 5, 8)
  mu <- c(0.4, 1.2, 2.5, 3.0, 4.5)
  list(y = y, eta = log(mu), mu = mu)
}

test_that("nbinom_obs + nbinom_extra matches dnbinom at moderate and small s", {
  fx <- nbinom_fixture()
  for (s in c(0.4, 1e-8)) {
    ad <- nbinom_joint_logdens(
      fx$y, fx$eta, s, "nbinom_obs", "nbinom_extra"
    )
    ref <- sum(stats::dnbinom(
      fx$y, mu = fx$mu, size = 1 / s^2, log = TRUE
    ))
    expect_equal(ad, ref, tolerance = 1e-8)
  }
})

test_that("nbinom density approaches dpois as s -> 0", {
  fx <- nbinom_fixture()
  pois <- sum(stats::dpois(fx$y, lambda = fx$mu, log = TRUE))
  ad_small <- nbinom_joint_logdens(
    fx$y, fx$eta, 1e-8, "nbinom_obs", "nbinom_extra"
  )
  ad_tiny <- nbinom_joint_logdens(
    fx$y, fx$eta, 1e-12, "nbinom_obs", "nbinom_extra"
  )
  expect_equal(ad_small, pois, tolerance = 1e-6)
  expect_equal(ad_tiny, pois, tolerance = 1e-10)
})

test_that("nbinom_size_obs + nbinom_size_extra matches dnbinom at moderate s", {
  fx <- nbinom_fixture()
  s <- 0.4
  ad <- nbinom_joint_logdens(
    fx$y, fx$eta, s, "nbinom_size_obs", "nbinom_size_extra"
  )
  ref <- sum(stats::dnbinom(
    fx$y, mu = fx$mu, size = 1 / s^2, log = TRUE
  ))
  expect_equal(ad, ref, tolerance = 1e-8)
})

test_that("formula fits succeed for nbinom() and nbinom_size()", {
  set.seed(21)
  n <- 200L
  n_re <- 6L
  g <- sample(n_re, n, replace = TRUE)
  re <- rnorm(n_re, sd = 0.25)
  x <- rbinom(n, 1, 0.5)
  eta <- 0.8 + 0.4 * x + re[g]
  nb_sd <- 0.35
  z <- rgamma(n, nb_sd^(-2), nb_sd^(-2))
  dat <- data.frame(
    y = rpois(n, exp(eta) * z),
    x = x,
    g = factor(g)
  )

  fit_sd <- adlaplace::adlaplace(
    adlaplace::nbinom(y, lower = 1e-9, init = 0.2) ~ x + adlaplace::iid(g, init = 0.3),
    data = dat,
    config = list(num_shards = 8L),
    control = list(maxit = 80L),
    verbose = FALSE
  )
  fit_size <- adlaplace::adlaplace(
    adlaplace::nbinom_size(y, lower = 1e-9, init = 0.2) ~ x + adlaplace::iid(g, init = 0.3),
    data = dat,
    config = list(num_shards = 8L),
    control = list(maxit = 80L),
    verbose = FALSE
  )

  expect_s3_class(fit_sd, "adlaplace_fit")
  expect_s3_class(fit_size, "adlaplace_fit")
  expect_true(is.finite(as.numeric(logLik(fit_sd))))
  expect_true(is.finite(as.numeric(logLik(fit_size))))
})
