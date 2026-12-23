# adlaplace 0.8.3

* Record the outer optimization trace: every gradient evaluation appends the
  objective, the parameters and the gradient to a file, and `adlaplace()`
  stores the rows in `details$outer_trace`. `trace_file` keeps the file;
  otherwise a temporary file is used.
* Add `outer_hessian()` to estimate the outer Hessian at the estimate from
  the trace, without `optimHess()`. Directions that are flat, negatively
  curved or barely explored give `NA` standard errors.
* Add `scan_outer()` to evaluate poorly behaved directions on a wide grid,
  looking for a maximum the optimizer missed, and `refit_simplex()` to
  re-optimize with Nelder-Mead in those directions and finish with L-BFGS-B.

# adlaplace 0.8.2

* Stop stripping debug symbols from the shared object on Linux (removed the
  post-link `strip --strip-debug` step from `src/Makevars.in`), per the CRAN
  policy on diagnostic information in shared objects.
* Separate the everyday API from the extension API in the documentation: a
  package overview page (`?adlaplace-package`), `@family` cross-links
  (fitting, response families, model terms, inference, Laplace pipeline,
  extension API), and a grouped pkgdown function reference. Topics only
  needed by backend packages (e.g. `group_index()`, `by_group`,
  `term_data_setup()`, `model_term`) are now tagged internal (`\keyword{internal}`);
  they remain exported and documented.

# adlaplace 0.7.5

* Speed up sparse `Linv` fill (`linv_update`) and `half_H_inv` lookups after
  the outer Hessian, matching `Matrix::solve` flop order.
* Add `psd()` generic and an `iwp` method for the predictive SD of an
  integrated Wiener process (knot-spacing scaled).
* Add `psd_prior()` to build an exponential PC prior on that predictive SD.
