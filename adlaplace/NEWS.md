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
