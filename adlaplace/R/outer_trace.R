# Outer optimization trace: recording, Hessian from the trace, direction
# scan, and simplex refit.

#' @noRd
.append_outer_trace <- function(trace_file, value, par, gradient) {
  line <- paste(
    sprintf("%.17g", c(value, par, gradient)),
    collapse = " "
  )
  cat(line, "\n", sep = "", file = trace_file, append = TRUE)
  invisible(NULL)
}

#' Open the trace file for one fit and count the rows already present
#'
#' @noRd
.open_outer_trace <- function(trace_file) {
  temporary <- is.null(trace_file)
  if (temporary) {
    trace_file <- tempfile("adlaplace_outer_trace_", fileext = ".txt")
  } else {
    trace_file <- as.character(trace_file)[1L]
  }
  skip <- if (file.exists(trace_file)) {
    length(readLines(trace_file, warn = FALSE))
  } else {
    0L
  }
  list(file = trace_file, skip = skip, temporary = temporary)
}

#' Read trace rows written after the first \code{skip} lines
#'
#' An incomplete last line, for example after an interrupted session, is
#' dropped.
#'
#' @noRd
.read_outer_trace <- function(trace_file, labels, skip = 0L) {
  p <- length(labels)
  lines <- if (file.exists(trace_file)) {
    readLines(trace_file, warn = FALSE)
  } else {
    character()
  }
  if (skip > 0L) {
    lines <- lines[-seq_len(min(skip, length(lines)))]
  }
  rows <- lapply(lines, function(line) {
    v <- suppressWarnings(as.numeric(strsplit(trimws(line), "\\s+")[[1L]]))
    if (length(v) == 1L + 2L * p && !anyNA(v)) v else NULL
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows)) {
    rows <- matrix(numeric(), 0L, 1L + 2L * p)
  }
  parameters <- rows[, 1L + seq_len(p), drop = FALSE]
  gradient <- rows[, 1L + p + seq_len(p), drop = FALSE]
  colnames(parameters) <- labels
  colnames(gradient) <- labels
  trace <- data.frame(neg_log_lik = rows[, 1L])
  trace$parameters <- parameters
  trace$gradient <- gradient
  trace
}

#' @noRd
.empty_outer_trace <- function(labels) {
  .read_outer_trace(tempfile(), labels)
}

#' @noRd
.rbind_outer_trace <- function(a, b) {
  if (is.null(a) || nrow(a) == 0L) {
    return(b)
  }
  if (is.null(b) || nrow(b) == 0L) {
    return(a)
  }
  out <- data.frame(neg_log_lik = c(a$neg_log_lik, b$neg_log_lik))
  out$parameters <- rbind(a$parameters, b$parameters)
  out$gradient <- rbind(a$gradient, b$gradient)
  out
}

#' Record evaluations made by a post-fit function
#'
#' Returns a list with \code{args}, to pass to \code{outer_fn} /
#' \code{outer_gr}, and an environment \code{env} holding the new rows in
#' \code{env$trace}.
#'
#' @noRd
.trace_recorder <- function(fit) {
  labels <- fit$par_info$label
  env <- new.env(parent = emptyenv())
  env$file <- tempfile("adlaplace_outer_trace_", fileext = ".txt")
  env$trace <- .empty_outer_trace(labels)
  env$collect <- function() {
    env$trace <- .rbind_outer_trace(
      env$trace, .read_outer_trace(env$file, labels)
    )
    unlink(env$file)
    env$trace
  }
  args <- list(
    config = fit$config,
    cache = fit$cache,
    ad_pack = fit$ad_pack,
    control_inner = fit$control_inner,
    trace_file = env$file
  )
  list(args = args, env = env)
}

#' Evaluate the objective and gradient at one point, recording both
#'
#' The gradient call is served from the cache, so the point costs one Laplace
#' evaluation.
#'
#' @noRd
.trace_eval <- function(x, rec) {
  value <- do.call(outer_fn, c(list(x = x), rec$args))
  gradient <- do.call(outer_gr, c(list(x = x), rec$args))
  list(value = as.numeric(value), gradient = as.numeric(gradient))
}

#' @noRd
.check_live_fit <- function(fit, fn) {
  if (!inherits(fit, "adlaplace_fit")) {
    stop(fn, "() needs an adlaplace_fit object", call. = FALSE)
  }
  if (!methods::is(fit$ad_pack, "ad_pack") || !is.environment(fit$cache)) {
    stop(
      fn, "() needs the ad_pack and cache of the fit; ",
      "run it before dropping them",
      call. = FALSE
    )
  }
  invisible(fit)
}

#' @noRd
.fit_trace <- function(fit, fn) {
  trace <- fit$details$outer_trace
  if (is.null(trace) || nrow(trace) == 0L) {
    stop(
      fn, "() needs the outer trace; the fit has none",
      call. = FALSE
    )
  }
  trace
}

#' Point the trace is compared with: the estimate, or the best row after a
#' failed optimization
#'
#' @noRd
.trace_reference <- function(fit, trace) {
  x0 <- as.numeric(fit$par_info$mle_internal)
  best <- which.min(trace$neg_log_lik)
  at_mode <- !anyNA(x0) && !is.null(fit$details$deriv$d_neg_log_lik)
  if (at_mode) {
    f0 <- as.numeric(fit$details$neg_log_lik)
    g0 <- as.numeric(fit$details$deriv$d_neg_log_lik)
  } else {
    x0 <- as.numeric(trace$parameters[best, ])
    f0 <- trace$neg_log_lik[best]
    g0 <- as.numeric(trace$gradient[best, ])
  }
  list(x = x0, value = f0, gradient = g0, at_mode = at_mode)
}

#' Weighted symmetric least squares for the Hessian
#'
#' Solves \code{min sum_i w_i ||H s_i - y_i||^2 + lambda ||H - h0 I||^2} over
#' symmetric \code{H} (Higham 1988, with a ridge). \code{S} and \code{Y} hold
#' parameter and gradient differences as rows.
#'
#' @noRd
.symmetric_hessian_fit <- function(S, Y, w, lambda, h0) {
  p <- ncol(S)
  M <- crossprod(S * sqrt(w))
  C <- crossprod(Y * w, S)
  C <- C + t(C)
  e <- eigen(M, symmetric = TRUE)
  U <- e$vectors
  d <- pmax(e$values, 0)
  Ct <- crossprod(U, C %*% U)
  Ht <- (Ct + 2 * lambda * h0 * diag(p)) / (outer(d, d, "+") + 2 * lambda)
  list(H = U %*% Ht %*% t(U), M = M, support = d)
}

#' Estimate the Hessian at the reference point from trace rows
#'
#' @noRd
.trace_hessian_estimate <- function(trace, ref, parscale, power) {
  p <- length(ref$x)
  S <- sweep(sweep(trace$parameters, 2L, ref$x), 2L, parscale, "/")
  Y <- sweep(sweep(trace$gradient, 2L, ref$gradient), 2L, parscale, "*")
  r <- sqrt(rowSums(S^2))
  keep <- which(r > 1e-7 & is.finite(r) & rowSums(is.finite(Y)) == p)
  S <- S[keep, , drop = FALSE]
  Y <- Y[keep, , drop = FALSE]
  r <- r[keep]
  if (nrow(S) < 2L) {
    stop("the outer trace has too few distinct points", call. = FALSE)
  }
  curvature <- rowSums(S * Y)
  # Distant steps with negative curvature say little about the Hessian at
  # the mode. Rows close to the mode are kept.
  screened <- curvature <= 0 & r > stats::median(r)
  w <- 1 / (r^power + 1e-12)
  w[screened] <- w[screened] * 1e-3
  closest <- which.min(r)
  h0 <- max(abs(curvature[closest]) / r[closest]^2, 1e-8)
  M <- crossprod(S * sqrt(w))
  lambda <- 1e-6 * max(eigen(M, symmetric = TRUE, only.values = TRUE)$values)
  fit <- .symmetric_hessian_fit(S, Y, w, lambda, h0)

  # Held-out check: refit without every fifth row and predict its gradient.
  # Only held-out rows in the nearer half count, since the Hessian is wanted
  # at the mode and distant rows carry the non-quadratic part of the surface.
  held <- seq_len(nrow(S)) %% 5L == 0L
  scored <- held & r <= stats::median(r)
  held_error <- NA_real_
  if (sum(scored) >= 1L && sum(!held) >= 2L) {
    Hf <- .symmetric_hessian_fit(
      S[!held, , drop = FALSE], Y[!held, , drop = FALSE], w[!held], lambda, h0
    )$H
    pred <- S[scored, , drop = FALSE] %*% Hf
    held_error <- sqrt(
      sum((pred - Y[scored, , drop = FALSE])^2) / sum(Y[scored, , drop = FALSE]^2)
    )
  }
  list(
    H = fit$H,
    M = fit$M,
    S = S,
    Y = Y,
    r = r,
    rows = keep,
    screened = sum(screened),
    held_out_error = held_error,
    power = power
  )
}

#' Classify Hessian directions by curvature and exploration
#'
#' @noRd
.classify_directions <- function(est) {
  e <- eigen(est$H, symmetric = TRUE)
  p <- ncol(est$H)
  curvature <- e$values
  cmax <- max(abs(curvature), 1e-12)
  explored <- vapply(seq_len(p), function(j) {
    as.numeric(crossprod(e$vectors[, j], est$M %*% e$vectors[, j]))
  }, numeric(1))
  explored <- explored / max(explored, 1e-300)
  spread <- apply(est$S, 2L, function(s) diff(range(s)))
  status <- rep("ok", p)
  status[explored < 1e-4] <- "unexplored"
  status[status == "ok" & curvature < 1e-6 * cmax & curvature > -1e-6 * cmax] <- "flat"
  status[curvature <= -1e-6 * cmax] <- "negative"
  list(
    vectors = e$vectors,
    curvature = curvature,
    explored = explored,
    status = status,
    spread = spread
  )
}

#' Outer Hessian from the optimization trace
#'
#' Estimates the Hessian of the negative Laplace log-likelihood at the
#' estimate from the parameters and gradients recorded during optimization,
#' without running \code{\link[stats]{optimHess}}. Near the mode, gradient
#' differences satisfy \code{g_i - g_0 = H (x_i - x_0)}. A symmetric \code{H}
#' is fitted to all recorded rows by weighted least squares, with more weight
#' on rows near the mode and a small ridge in directions the optimizer barely
#' explored.
#'
#' Directions with flat or negative curvature, or that were barely explored,
#' are left out of the inverse. Parameters that load on them (absolute
#' loading above 0.3) get \code{NA} standard errors. Use
#' \code{\link{scan_outer}()} to check those directions.
#'
#' @param fit An \code{adlaplace_fit} object with \code{details$outer_trace}.
#' @param overwrite Logical. Replace an existing \code{optimHess} Hessian.
#' @param n_extra Number of new gradient evaluations in the least explored
#'   directions, used to improve the estimate. Needs the live \code{ad_pack}.
#' @param n_check Number of parameter vectors drawn from the estimated normal
#'   approximation. The change in the objective is compared with the change
#'   predicted by the Hessian. Needs the live \code{ad_pack}.
#'
#' @return \code{fit} with \code{details$outer_opt$hessian},
#'   \code{details$vcov} and the standard-error columns of \code{par_info}
#'   filled in, and diagnostics in \code{details$trace_hessian}: the Hessian,
#'   direction curvature, exploration and status, the held-out gradient
#'   error, predicted and recorded objective changes, and any check draws.
#'
#' @seealso \code{\link{scan_outer}}, \code{\link{refit_simplex}}
#' @export
#' @family model fitting
outer_hessian <- function(fit, overwrite = FALSE, n_extra = 0L, n_check = 0L) {
  if (!inherits(fit, "adlaplace_fit")) {
    stop("outer_hessian() needs an adlaplace_fit object", call. = FALSE)
  }
  trace <- .fit_trace(fit, "outer_hessian")
  n_extra <- as.integer(n_extra)[1L]
  n_check <- as.integer(n_check)[1L]
  if ((n_extra > 0L || n_check > 0L)) {
    .check_live_fit(fit, "outer_hessian")
  }
  has_optim_hess <- !is.null(fit$details$outer_opt$hessian) &&
    !identical(fit$details$hessian_source, "trace")
  if (has_optim_hess && !isTRUE(overwrite)) {
    message("keeping the existing optimHess Hessian; use overwrite = TRUE to replace it")
    return(fit)
  }

  labels <- fit$par_info$label
  parscale <- fit$par_info$parscale
  ref <- .trace_reference(fit, trace)

  rec <- NULL
  if (n_extra > 0L) {
    rec <- .trace_recorder(fit)
    est0 <- .best_trace_estimate(trace, ref, parscale)
    cls0 <- .classify_directions(est0)
    order_j <- order(cls0$explored)
    for (k in seq_len(n_extra)) {
      j <- order_j[(k - 1L) %% length(order_j) + 1L]
      step <- parscale * cls0$vectors[, j] * ifelse(k %% 2L, 1, -1)
      x <- pmin(pmax(ref$x + step, fit$par_info$lower), fit$par_info$upper)
      .trace_eval(x, rec)
    }
    trace <- .rbind_outer_trace(trace, rec$env$collect())
    fit$details$outer_trace <- trace
  }

  est <- .best_trace_estimate(trace, ref, parscale)
  cls <- .classify_directions(est)
  H <- sweep(sweep(est$H, 1L, parscale, "/"), 2L, parscale, "/")
  dimnames(H) <- list(labels, labels)

  ok <- cls$status == "ok"
  V <- matrix(0, length(labels), length(labels))
  if (any(ok)) {
    Vk <- cls$vectors[, ok, drop = FALSE]
    # sweep() divides column j of Vk by curvature j; "/" would recycle by column.
    V <- tcrossprod(sweep(Vk, 2L, cls$curvature[ok], "/"), Vk)
  }
  # Back to the internal scale.
  V <- sweep(sweep(V, 1L, parscale, "*"), 2L, parscale, "*")
  bad <- which(!ok)
  loads <- rep(FALSE, length(labels))
  if (length(bad)) {
    loads <- apply(abs(cls$vectors[, bad, drop = FALSE]) > 0.3, 1L, any)
  }
  se_internal <- sqrt(pmax(0, diag(V)))
  se_internal[loads] <- NA_real_
  V[loads, ] <- NA_real_
  V[, loads] <- NA_real_
  dimnames(V) <- list(labels, labels)

  # Predicted versus recorded change in the objective near the mode.
  near <- est$r <= stats::quantile(est$r, 0.5)
  predicted <- 0.5 * rowSums((est$S %*% est$H) * est$S)
  recorded <- trace$neg_log_lik[est$rows] - ref$value -
    rowSums(sweep(est$S, 2L, ref$gradient * parscale, "*"))

  check <- NULL
  if (n_check > 0L && any(ok) && !any(loads)) {
    if (is.null(rec)) {
      rec <- .trace_recorder(fit)
    }
    R <- tryCatch(chol(V), error = function(e) NULL)
    if (!is.null(R)) {
      draws <- matrix(stats::rnorm(n_check * length(labels)), n_check) %*% R
      actual <- vapply(seq_len(n_check), function(i) {
        x <- pmin(pmax(ref$x + draws[i, ], fit$par_info$lower), fit$par_info$upper)
        .trace_eval(x, rec)$value - ref$value
      }, numeric(1))
      expected <- 0.5 * rowSums((draws %*% solve(V)) * draws)
      check <- data.frame(actual = actual, predicted = expected)
    }
    fit$details$outer_trace <- .rbind_outer_trace(
      fit$details$outer_trace, rec$env$collect()
    )
  }

  fit$par_info$se_internal <- se_internal
  log_idx <- fit$par_info$log %in% TRUE
  fit$par_info$se <- ifelse(log_idx, NA_real_, se_internal)
  if (is.null(fit$details$outer_opt)) {
    fit$details$outer_opt <- list(par = ref$x)
  }
  fit$details$outer_opt$hessian <- H
  fit$details$vcov <- V
  fit$details$hessian_source <- "trace"
  fit$details$trace_hessian <- list(
    hessian = H,
    curvature = stats::setNames(cls$curvature, NULL),
    explored = cls$explored,
    status = cls$status,
    vectors = cls$vectors,
    spread = stats::setNames(cls$spread, labels),
    held_out_error = est$held_out_error,
    weight_power = est$power,
    screened_rows = est$screened,
    objective_check = data.frame(
      recorded = recorded[near], predicted = predicted[near]
    ),
    draws = check,
    at_mode = ref$at_mode
  )
  fit
}

#' Fit with weight power 2 and 4, keep the lower held-out error
#'
#' @noRd
.best_trace_estimate <- function(trace, ref, parscale) {
  fits <- lapply(c(2, 4), function(pw) {
    .trace_hessian_estimate(trace, ref, parscale, pw)
  })
  err <- vapply(fits, function(f) f$held_out_error, numeric(1))
  if (all(is.na(err))) {
    return(fits[[1L]])
  }
  fits[[which.min(replace(err, is.na(err), Inf))]]
}

#' Split parameter space into well-behaved and poorly behaved directions
#'
#' Works in \code{parscale} units. A poorly behaved Hessian direction that is
#' almost one parameter (loading above 0.9) is replaced by that parameter's
#' axis. Well-behaved directions are made orthogonal to the poor ones.
#'
#' @noRd
.outer_directions <- function(fit, max_directions = 5L) {
  th <- fit$details$trace_hessian
  if (is.null(th)) {
    stop("run outer_hessian() first", call. = FALSE)
  }
  labels <- fit$par_info$label
  parscale <- fit$par_info$parscale
  p <- length(labels)
  poor_idx <- which(th$status != "ok")
  poor <- list()
  used <- integer()
  for (j in poor_idx) {
    v <- th$vectors[, j]
    k <- which.max(abs(v))
    if (abs(v[k]) > 0.9 && !(k %in% used)) {
      axis <- rep(0, p)
      axis[k] <- 1
      poor[[length(poor) + 1L]] <- list(
        vector = axis, label = labels[k], status = th$status[j], axis = k
      )
      used <- c(used, k)
    } else {
      poor[[length(poor) + 1L]] <- list(
        vector = v, label = paste0("direction ", j), status = th$status[j],
        axis = NA_integer_
      )
    }
  }
  skipped <- character()
  if (length(poor) > max_directions) {
    skipped <- vapply(poor[-seq_len(max_directions)], `[[`, character(1), "label")
    poor <- poor[seq_len(max_directions)]
  }
  P <- if (length(poor)) {
    qr.Q(qr(do.call(cbind, lapply(poor, `[[`, "vector"))), complete = FALSE)
  } else {
    matrix(numeric(), p, 0L)
  }
  ok_idx <- which(th$status == "ok")
  W <- matrix(numeric(), p, 0L)
  W_scale <- numeric()
  if (length(ok_idx)) {
    Wk <- th$vectors[, ok_idx, drop = FALSE]
    if (ncol(P)) {
      Wk <- Wk - P %*% crossprod(P, Wk)
    }
    nrm <- sqrt(colSums(Wk^2))
    keep <- nrm > 1e-8
    W <- sweep(Wk[, keep, drop = FALSE], 2L, nrm[keep], "/")
    W_scale <- 1 / sqrt(th$curvature[ok_idx][keep])
  }
  list(
    poor = poor,
    P = P,
    W = W,
    W_scale = W_scale,
    parscale = parscale,
    labels = labels,
    skipped = skipped
  )
}

#' One Newton step in the well-behaved directions, limited to a few SEs
#'
#' @noRd
.newton_correct <- function(x, gradient, dirs, fit, limit = 3) {
  if (!ncol(dirs$W)) {
    return(x)
  }
  ps <- dirs$parscale
  g_scaled <- gradient * ps
  coef <- -dirs$W_scale^2 * as.numeric(crossprod(dirs$W, g_scaled))
  coef <- pmax(pmin(coef, limit), -limit)
  step <- ps * as.numeric(dirs$W %*% (dirs$W_scale * coef))
  pmin(pmax(x + step, fit$par_info$lower), fit$par_info$upper)
}

#' Evaluate a point, optionally correcting the well-behaved directions
#'
#' @noRd
.eval_corrected <- function(x, rec, dirs, fit, correct) {
  ev <- .trace_eval(x, rec)
  if (isTRUE(correct) && ncol(dirs$W)) {
    x2 <- .newton_correct(x, ev$gradient, dirs, fit)
    if (max(abs(x2 - x)) > 0) {
      ev2 <- .trace_eval(x2, rec)
      if (is.finite(ev2$value) && ev2$value < ev$value) {
        return(c(ev2, list(x = x2)))
      }
    }
  }
  c(ev, list(x = x))
}

#' Grid along one poor direction, within the bounds
#'
#' The range covers the starting value, every value visited in the trace, and
#' several \code{parscale} units either side of the estimate.
#'
#' @noRd
.direction_grid <- function(fit, trace, ref, dirs, k, n_points) {
  v <- dirs$P[, k]
  ps <- dirs$parscale
  t_of <- function(X) as.numeric(sweep(sweep(X, 2L, ref$x), 2L, ps, "/") %*% v)
  visited <- t_of(trace$parameters)
  start <- as.numeric(fit$par_info$init)
  span <- max(abs(c(visited, t_of(matrix(start, 1L)))), 4) + 4
  # Largest move along v that stays inside the bounds.
  step <- ps * v
  room <- function(bound, sign) {
    d <- (bound - ref$x) / (sign * step)
    d <- d[is.finite(d) & sign * step != 0]
    if (length(d)) max(0, min(d[d >= 0], Inf)) else Inf
  }
  hi <- min(span, room(fit$par_info$upper, 1), room(fit$par_info$lower, -1))
  lo <- -min(span, room(fit$par_info$lower, 1), room(fit$par_info$upper, -1))
  # A log-scale parameter whose value is near zero, such as an SD below
  # 0.01, can be flat over the range the optimizer visited. Scan it up to a
  # moderate value (3 on the natural scale).
  axis <- dirs$poor[[k]]$axis
  if (!is.na(axis) && isTRUE(fit$par_info$log[axis]) &&
    ref$x[axis] < log(0.01)) {
    hi_axis <- (log(3) - ref$x[axis]) / ps[axis] * sign(v[axis])
    if (hi_axis > 0) {
      hi <- min(max(hi, hi_axis), room(fit$par_info$upper, 1), room(fit$par_info$lower, -1))
    } else {
      lo <- -min(max(-lo, -hi_axis), room(fit$par_info$lower, -1), room(fit$par_info$upper, -1))
    }
  }
  grid <- unique(c(seq(lo, hi, length.out = n_points), 0))
  sort(grid[grid >= lo - 1e-12 & grid <= hi + 1e-12])
}

#' Scan poorly behaved directions for a maximum the optimizer missed
#'
#' Uses \code{\link{outer_hessian}()} to split the parameters into
#' well-behaved directions and poorly behaved ones: flat, negatively curved,
#' or barely explored. Each poorly behaved direction is evaluated on a widely
#' spaced grid, within the parameter bounds. At each point the well-behaved
#' parameters can take one Newton step, so holding them fixed does not hide a
#' better maximum. Brackets where the slopes point toward each other are
#' refined with a few more evaluations.
#'
#' This is a diagnostic. A scan can still miss a narrow maximum between grid
#' points. \code{\link{refit_simplex}()} continues from the best point found.
#'
#' @param fit An \code{adlaplace_fit} with a live \code{ad_pack} and an outer
#'   trace.
#' @param max_directions Most poorly behaved directions to scan.
#' @param n_points Grid points per direction.
#' @param correct Logical; take a Newton step in the well-behaved directions
#'   at each grid point. This doubles the number of evaluations.
#'   A log-scale parameter below 0.01 on the natural scale is scanned up to 3.
#' @param tol Improvement in the log-likelihood, relative to the fit, that
#'   counts as a better point.
#'
#' @return An object of class \code{adlaplace_scan}: a list with the
#'   \code{profile} along each direction, the \code{best} point found,
#'   whether it \code{improved} on the fit, any \code{skipped} directions,
#'   and the fit's trace with the scan rows added (\code{trace}).
#'
#' @seealso \code{\link{outer_hessian}}, \code{\link{refit_simplex}}
#' @export
#' @family model fitting
scan_outer <- function(
    fit, max_directions = 5L, n_points = 8L, correct = TRUE, tol = 0.01) {
  .check_live_fit(fit, "scan_outer")
  trace <- .fit_trace(fit, "scan_outer")
  if (is.null(fit$details$trace_hessian) ||
    !identical(fit$details$hessian_source, "trace")) {
    fit <- outer_hessian(fit, overwrite = TRUE)
    trace <- fit$details$outer_trace
  }
  ref <- .trace_reference(fit, trace)
  dirs <- .outer_directions(fit, max_directions)
  rec <- .trace_recorder(fit)
  best <- list(x = ref$x, value = ref$value)

  profile <- lapply(seq_along(dirs$poor), function(k) {
    grid <- .direction_grid(fit, trace, ref, dirs, k, n_points)
    eval_t <- function(t) {
      x <- ref$x + t * dirs$parscale * dirs$P[, k]
      x <- pmin(pmax(x, fit$par_info$lower), fit$par_info$upper)
      ev <- .eval_corrected(x, rec, dirs, fit, correct)
      if (ev$value < best$value) {
        best <<- list(x = ev$x, value = ev$value)
      }
      ev
    }
    evals <- lapply(grid, eval_t)
    value <- vapply(evals, `[[`, numeric(1), "value")
    slope <- vapply(seq_along(grid), function(i) {
      sum(evals[[i]]$gradient * dirs$parscale * dirs$P[, k])
    }, numeric(1))
    # Slopes pointing toward each other bracket a local minimum.
    for (i in seq_len(length(grid) - 1L)) {
      if (slope[i] < 0 && slope[i + 1L] > 0) {
        for (t in grid[i] + c(0.25, 0.5, 0.75) * (grid[i + 1L] - grid[i])) {
          ev <- eval_t(t)
          grid <- c(grid, t)
          value <- c(value, ev$value)
          slope <- c(slope, sum(ev$gradient * dirs$parscale * dirs$P[, k]))
        }
      }
    }
    o <- order(grid)
    data.frame(
      direction = dirs$poor[[k]]$label,
      status = dirs$poor[[k]]$status,
      t = grid[o],
      neg_log_lik = value[o],
      slope = slope[o]
    )
  })
  new_trace <- rec$env$collect()
  structure(
    list(
      profile = profile,
      directions = dirs,
      best = best,
      reference_value = ref$value,
      improvement = ref$value - best$value,
      improved = isTRUE(ref$value - best$value > tol),
      skipped = dirs$skipped,
      trace = .rbind_outer_trace(trace, new_trace),
      tol = tol
    ),
    class = "adlaplace_scan"
  )
}

#' Methods for direction-scan results
#'
#' Print and plot methods for objects of class \code{"adlaplace_scan"}
#' returned by \code{\link{scan_outer}()}.
#'
#' @param x An \code{adlaplace_scan} object.
#' @param digits Number of significant digits to print.
#' @param ... Passed to downstream methods. For \code{plot}, passed to
#'   \code{\link[graphics]{plot}}.
#'
#' @return The input object, invisibly. \code{print} reports the lowest
#'   objective along each scanned direction and whether the best point
#'   improves on the fit. \code{plot} draws the objective along each
#'   scanned direction, relative to the fit.
#'
#' @name adlaplace_scan-methods
#' @seealso \code{\link{scan_outer}}, \code{\link{refit_simplex}}
#' @family model fitting
NULL

#' @rdname adlaplace_scan-methods
#' @method print adlaplace_scan
#' @export
print.adlaplace_scan <- function(x, digits = 4L, ...) {
  if (!length(x$profile)) {
    cat("No poorly behaved directions; nothing to scan.\n")
    return(invisible(x))
  }
  cat("Scan of poorly behaved directions\n\n")
  for (pr in x$profile) {
    cat(
      pr$direction[1L], " (", pr$status[1L], "): lowest objective ",
      format(min(pr$neg_log_lik), digits = digits + 4L),
      " at t = ", format(pr$t[which.min(pr$neg_log_lik)], digits = digits),
      "\n",
      sep = ""
    )
  }
  if (length(x$skipped)) {
    cat("Not scanned:", paste(x$skipped, collapse = ", "), "\n")
  }
  cat(
    "\nBest point improves the log-likelihood by ",
    format(x$improvement, digits = digits),
    if (x$improved) " (better than the fit)\n" else " (no improvement)\n",
    sep = ""
  )
  invisible(x)
}

#' @rdname adlaplace_scan-methods
#' @method plot adlaplace_scan
#' @export
plot.adlaplace_scan <- function(x, ...) {
  n <- length(x$profile)
  if (!n) {
    return(invisible(x))
  }
  old <- graphics::par(mfrow = grDevices::n2mfrow(n))
  on.exit(graphics::par(old))
  for (pr in x$profile) {
    graphics::plot(
      pr$t, pr$neg_log_lik - x$reference_value,
      type = "b", xlab = paste(pr$direction[1L], "(parscale units)"),
      ylab = "objective minus fit", ...
    )
    graphics::abline(h = 0, lty = 2)
  }
  invisible(x)
}

#' Re-optimize with Nelder-Mead, guided by the outer trace
#'
#' By default (\code{directions = "poor"}) the search moves only in the
#' poorly behaved directions found by \code{\link{outer_hessian}()}, starting
#' from the best point found by \code{\link{scan_outer}()}. The well-behaved
#' parameters take one Newton step at each point. Only the parameter bounds
#' restrict the search. If the result improves on the fit, L-BFGS-B finishes
#' on all parameters.
#'
#' With \code{directions = "all"}, Nelder-Mead polishes all parameters in
#' coordinates scaled by the trace Hessian. Each trace row adds a cut that,
#' for a convex objective, the minimum must satisfy, and points outside those
#' cuts and the bounds get a penalty without a Laplace evaluation. Rows whose
#' cuts are contradicted by another recorded value are dropped.
#'
#' Neither option runs \code{\link[stats]{optimHess}}. Standard errors of the
#' returned fit come from \code{\link{outer_hessian}()}.
#'
#' @param fit An \code{adlaplace_fit} with a live \code{ad_pack} and an outer
#'   trace.
#' @param directions \code{"poor"} or \code{"all"}.
#' @param scan An \code{adlaplace_scan} from \code{scan_outer()}. When
#'   \code{NULL}, the scan is run.
#' @param maxit Maximum Nelder-Mead iterations.
#' @param tol Improvement in the log-likelihood that counts as better.
#' @param ... Passed to \code{\link{scan_outer}()} when \code{scan} is
#'   \code{NULL}.
#'
#' @return An \code{adlaplace_fit} with the combined trace. When nothing
#'   improves on the fit, the original estimate is kept.
#'
#' @seealso \code{\link{scan_outer}}, \code{\link{outer_hessian}}
#' @export
#' @family model fitting
refit_simplex <- function(
    fit, directions = c("poor", "all"), scan = NULL, maxit = 500L,
    tol = 0.01, ...) {
  directions <- match.arg(directions)
  .check_live_fit(fit, "refit_simplex")
  trace <- .fit_trace(fit, "refit_simplex")
  if (is.null(fit$details$trace_hessian) ||
    !identical(fit$details$hessian_source, "trace")) {
    fit <- outer_hessian(fit, overwrite = TRUE)
    trace <- fit$details$outer_trace
  }
  ref <- .trace_reference(fit, trace)
  rec <- .trace_recorder(fit)
  best_seen <- list(x = ref$x, value = ref$value)
  note <- function(x, value) {
    if (is.finite(value) && value < best_seen$value) {
      best_seen <<- list(x = x, value = value)
    }
  }

  if (directions == "poor") {
    if (is.null(scan)) {
      scan <- scan_outer(fit, tol = tol, ...)
    }
    trace <- scan$trace
    dirs <- scan$directions
    if (!length(dirs$poor)) {
      message("no poorly behaved directions; the fit is unchanged")
      return(fit)
    }
    start_x <- if (scan$best$value < ref$value) scan$best$x else ref$x
    note(start_x, min(scan$best$value, ref$value))
    objective_poor <- function(z) {
      x <- start_x + as.numeric(dirs$P %*% z) * dirs$parscale
      if (any(x < fit$par_info$lower - 1e-12) || any(x > fit$par_info$upper + 1e-12)) {
        return(best_seen$value + 1 + sum(pmax(fit$par_info$lower - x, 0) +
          pmax(x - fit$par_info$upper, 0)))
      }
      ev <- .eval_corrected(x, rec, dirs, fit, correct = TRUE)
      note(ev$x, ev$value)
      ev$value
    }
    if (ncol(dirs$P) == 1L) {
      # Nelder-Mead needs at least two dimensions.
      stats::optimize(objective_poor, interval = c(-8, 8))
    } else {
      stats::optim(
        rep(0, ncol(dirs$P)), objective_poor, method = "Nelder-Mead",
        control = list(maxit = maxit, reltol = 1e-10)
      )
    }
  } else {
    dirs <- .outer_directions(fit, max_directions = Inf)
    best_row <- which.min(trace$neg_log_lik)
    start_x <- if (trace$neg_log_lik[best_row] < ref$value) {
      as.numeric(trace$parameters[best_row, ])
    } else {
      ref$x
    }
    note(start_x, min(trace$neg_log_lik[best_row], ref$value))
    ps <- fit$par_info$parscale
    # Whitening: one unit is about one SE in well-behaved directions.
    B <- cbind(
      sweep(dirs$W, 2L, dirs$W_scale, "*"),
      dirs$P
    )
    if (!ncol(B)) {
      B <- diag(length(ps))
    }
    cuts <- .convex_cuts(trace, best_seen$value, tol)
    restarted <- FALSE
    repeat {
      objective_all <- function(u) {
        x <- start_x + ps * as.numeric(B %*% u)
        viol <- sum(pmax(fit$par_info$lower - x, 0) + pmax(x - fit$par_info$upper, 0))
        if (nrow(cuts$G)) {
          viol <- viol + sum(pmax(
            as.numeric(cuts$G %*% x) - cuts$rhs, 0
          ))
        }
        if (viol > 0) {
          return(best_seen$value + 1 + viol)
        }
        ev <- .trace_eval(x, rec)
        note(x, ev$value)
        ev$value
      }
      opt <- stats::optim(
        rep(0, ncol(B)), objective_all, method = "Nelder-Mead",
        control = list(maxit = maxit, reltol = 1e-10)
      )
      x_end <- start_x + ps * as.numeric(B %*% opt$par)
      active <- nrow(cuts$G) > 0L && any(
        as.numeric(cuts$G %*% x_end) - cuts$rhs > -1e-6
      )
      if (!active || restarted) {
        break
      }
      restarted <- TRUE
      # The solution sits against a cut; drop that cut and restart once.
      slack <- as.numeric(cuts$G %*% x_end) - cuts$rhs
      cuts <- list(
        G = cuts$G[slack <= -1e-6, , drop = FALSE],
        rhs = cuts$rhs[slack <= -1e-6]
      )
    }
  }

  trace <- .rbind_outer_trace(trace, rec$env$collect())
  fit$details$outer_trace <- trace
  if (!(ref$value - best_seen$value > tol)) {
    message(
      "Nelder-Mead did not improve the log-likelihood by more than ", tol,
      "; the original estimate is kept"
    )
    return(outer_hessian(fit, overwrite = TRUE))
  }

  # Finish with L-BFGS-B from the best point found.
  par_meta <- fit$model_data$term_data$info$parameters
  fin <- .trace_recorder(fit)
  outer <- fit_outer(
    fn = outer_fn,
    gr = outer_gr,
    par_meta = par_meta,
    method = "L-BFGS-B",
    control = utils::modifyList(
      list(maxit = 200L, parscale = par_meta$parscale), fit$control
    ),
    hessian = FALSE,
    start = best_seen$x,
    config = fit$config,
    ad_pack = fit$ad_pack,
    cache = fit$cache,
    control_inner = fit$control_inner,
    trace_file = fin$env$file
  )
  trace <- .rbind_outer_trace(trace, fin$env$collect())
  if (!is.null(outer$error) || outer$opt$value > best_seen$value) {
    outer <- list(
      opt = list(par = best_seen$x, value = best_seen$value, convergence = NA),
      par_info = .par_info_at(par_meta, best_seen$x),
      vcov = NULL
    )
  }
  new_fit <- .finish_adlaplace_fit(
    cl = fit$call,
    formula = fit$formula,
    md = fit$model_data,
    af = fit$ad_pack,
    config = fit$config,
    control = fit$control,
    control_inner = fit$control_inner,
    method = fit$method,
    cache = fit$cache,
    outer = outer,
    outer_trace = trace
  )
  outer_hessian(new_fit, overwrite = TRUE)
}

#' Cuts g_i' (x - x_i) <= f_best - f_i, dropping contradicted rows
#'
#' @noRd
.convex_cuts <- function(trace, f_best, tol = 0.01) {
  X <- trace$parameters
  G <- trace$gradient
  rhs <- f_best - trace$neg_log_lik + as.numeric(rowSums(G * X))
  # Row i requires g_i' x <= rhs_i. It is contradicted when that plane lies
  # above the recorded objective at another row j, allowing for the tolerance.
  slack <- sweep(tcrossprod(G, X), 1L, rhs) - (f_best - tol)
  recorded <- matrix(trace$neg_log_lik, nrow(X), nrow(X), byrow = TRUE)
  contradicted <- apply(slack > recorded + 1e-8, 1L, any)
  list(G = G[!contradicted, , drop = FALSE], rhs = rhs[!contradicted])
}

#' par_info at a given internal parameter vector, without standard errors
#'
#' @noRd
.par_info_at <- function(par_meta, x) {
  out <- .par_info_na(par_meta)
  log_idx <- par_meta$log %in% TRUE
  out$mle_internal <- as.numeric(x)
  out$mle <- ifelse(log_idx, exp(as.numeric(x)), as.numeric(x))
  out
}
