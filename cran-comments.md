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

#### local OS X install, R v4.5.3

The remote/manual check produced this NOTE:

```
    URL: https://www.ibge.gov.br/geociencias/organizacao-do-territorio/estrutura-territorial/15761-areas-dos-municipios.html?edicao=30133&t=acesso-ao-produto
      From: inst/doc/modeling-disease-using-PH.html
      Status: 403
      Message: Forbidden
```

I don't know why; the URL loads without redirection.

The same note includes the ORCID URLs, for example this one:

```
    URL: https://orcid.org/0000-0003-3126-9494
      From: man/ripserr.Rd
      Status: 403
      Message: Forbidden
```

The `DESCRIPTION` file is formatted as prescribed in "Writing R Extensions"; this may be a roxygen2 error, but i have not found it documented.

#### Win-Builder

Both Win-Builder checks produced this NOTE:

```
Possibly misspelled words in DESCRIPTION:
  CubicalRipser (75:53)
  Grindrod (73:45)
  Tillmann (73:35)
  Vietoris (77:8)
  filtrations (77:22, 77:68)
```

These words/names are all spelled correctly.

(One Win-Builder check additionally flagged the URLs above.)
