## Submission comments for version 2.0.0 (2026 Dec 23)

This is the second major release. It updates the CubicalRipser C++ library,
modifies the Ripser C++ library, and makes many changes on the R side.

### Test environments

The package is routinely tested with the `R-CMD-check` GitHub workflow.

Additional manual tests include the following:

* local OS X install, R v4.5.3
  * `devtools::check(env_vars = c('_R_CHECK_SUGGESTS_ONLY_' = "true"))`
  * `devtools::check(env_vars = c('_R_CHECK_DEPENDS_ONLY_' = "true"), vignettes = FALSE)`
  * `devtools::check(remote = TRUE, manual = TRUE)`
* Win-Builder
  * `devtools::check_win_oldrelease()`
  * `devtools::check_win_devel()`

The results are as follows.



#### local OS X installs, R v4.4.2

There were no ERRORs or WARNINGs. An occasional NOTE was presumably due to Internet connection speeds.

#### Win-Builder

The old release check produced the following extra component to the "incoming feasibility" NOTE:

```
Found the following (possibly) invalid URLs:
  URL: http://www.ipeadata.gov.br/Default.aspx
    From: man/case_predictors.Rd
          inst/doc/modeling-disease-using-PH.html
    Status: Error
    Message: Timeout was reached [www.ipeadata.gov.br]: Failed to connect to www.ipeadata.gov.br port 80 after 42105 ms: Could not connect to server
```

This is a different URL than was flagged in a previous submission, but it is also valid, though it triggers security flags on some browsers.
