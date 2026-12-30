# ripserr 2.0.0

Most changes in this version are breaking in that code produces different output under certain conditions.

## Vietoris-Rips PH

### coefficient fields

Repeated compilation with different compile-time option settings is used to expose a prime-modulus-coefficients binding alongside the default mod-2 binding, which are dispatched at run time by the a helper to the S3 wrapper methods (see #41).

The new `projective_plane` data set is taken from Ripser to illustrate that the two bindings differ.

### float to double

`Ripser` (the C++ library) stores values of the `value_t` type and `ratio` as floats. This is not incompatible with R, but R users are likely to expect numeric values to be handled as doubles. The C++ code in ripserr now stores and handles both values as doubles.

### threshold default and censored death values

`vietoris_rips(threshold)` now defaults to `NULL`, in which case it internally resets to `Inf`.
This version addresses #39 by encoding deaths that exceed the threshold as undefined (`NaN`) rather than infinite (`Inf`) then converting these values to missing (`NA_REAL`) while populating the `Rcpp::NumericMatrix` returned to R.
A single infinite degree-0 feature for the connected component is associated with the point of first index.

### sliding window embeddings of multivariable time series

The time-series embedding arguments are renamed to `embed_dim`, `embed_delay`, and `stride`; the old names are deprecated with warnings.

Previously only univariable time series could be passed to `vietoris_rips()` via the sliding window embedding (used for quasi-attractor detection).
An additional unexported embedding function has been written to handle multivariable time series, dispatched via `vietoris_rips.mts()`. (It underperforms the original function on univariable time series, which therefore continue to rely on the original.)

Furthermore, whereas `embed_dim` previously defaulted to `2`, it now defaults to the number of observations per time unit of a time series as recovered by `tsp()`, if at least `2`.

Two character-valued methods may be passed to `embed_delay`, which also now defaults to a quarter-period for time series.

### new arguments

The newly exposed `vietoris_rips(min_ratio)` parameter limits the collection of persistent pairs to those above a given death-to-birth ratio.

## cubical PH

### source code upgrade

The `CubicalRipser` C++ library has been replaced with a more recent version.
This deprecates `cubical(method)`, which now triggers a warning when passed, since only the link join method is supported.

#### threshold default and censored death values

`cubical(threshold)` now defaults to `NULL`, in which case it internally resets to `.Machine$double.xmax` (no effective cutoff).
Features with death at the threshold are filtered from the return value and recoded to `NA`.

#### new arguments

The newly exposed `cubical(construction)` parameter takes `"vertex"` (the default) or `"top_dimension"`.
The newly exposed `cubical(max_dim)` parameter caps the homology dimensions computed.
The newly exposed `cubical(top_dim)` and `cubical(embedded)` parameters control Alexander-duality top-dimension computation and the embedded construction, respectively.

### functionality for time series and 1-dimensional arrays

`cubical()` can now handle 1-dimensional arrays (for which no dedicated source code previously existed) by treating them as 2-dimensional (with an expanse of 1 in the second dimension).
This enables the new method `cubical.numeric()` to accept vectors.

The new `cubical.ts()` method checks that the input is not multivariate (erring if it is) and passes the un-classed object to `cubical.numeric()`.

### array size limits

Previous caps on array sizes have been relaxed following the source code upgrade.

### deaths before births and superlevel set filtrations

A character argument `level_set` has been added to `cubical` that, when passed `"superlevel"`, will pre- and post-transform `x` (and `threshold`) in order to obtain superlevel set persistent homology.
It replaces the logical `sublevel` argument, which was long available in the development version.
Enabling this, an assertion that all `birth < death` has been removed from checks of persistence data.

### censored and infinite features

As with `vietoris_rips()`, `cubical()` now also encodes censored deaths as `NA` and the essential degree-0 feature as `Inf` (or `-Inf` if `level_set = "superlevel"`).
Additionally, errors on arrays with infinite entries are fixed and new unit tests added.

## argument changes

* The `dataset` argument of `vietoris_rips()` and `cubical()` is deprecated in favor of `x`.
* The deprecated `dim` argument of `vietoris_rips()` has been removed.
* The `p` argument of `vietoris_rips()` (non-functional in previous releases) has been replaced by `modulus`; passing `p` now errors to alert users to revisit its use.
* The shared arguments now appear in the order `x`, `max_dim`, `threshold` before engine-specific arguments.
* The `filtration` argument of `cubical()` is renamed to `construction`.

## data

`aegypti` and `case_predictors` are now bundled as `aegypti_prediction`; a single `data("aegypti_prediction")` call loads both objects.
The legacy calls `data("aegypti")` and `data("case_predictors")` no longer work.

## additional changes

The `print()` method for the `PHom` class is more concise, printing only feature counts and the parameter range.

The test suite and the infrastructure supporting it have been converted from **testthat** to **tinytest**.
Along the way, a bug in `as.PHom()` that failed to select and reorder specified columns was fixed.

Likelihood ratio tests are now performed manually in a vignette; the **lmtest** dependency is removed.

A new vignette illustrates cubical persistence for medical image analysis.

# ripserr 1.0.0

This major version replaces an outdated version of the Ripser C++ library with its current version.

# ripserr 0.4.0

This minor edition includes the `blackhole` data set along with its accompanying documentation and R script.

# ripserr 0.3.0

This minor version subsumes several contributions over 4+ years, including invisibly returning persistence data on `print()`, an additional vignette, and debugging & correcting of documentation.

# ripserr 0.2.0

## Changes

* `vietoris_rips` and `cubical` are now S3 generics
* `vietoris_rips` accepts objects of class `data.frame`, `matrix`, `numeric`, `ts`, and `dist`
* `cubical` accepts objects of class `array` and `matrix` (for r-oldrel, in which not all `matrix` objects are also of class `array`)
* `vietoris_rips` and `cubical` return objects of class `PHom` and `data.frame` (instead of either `data.frame` or `matrix` previously)

# ripserr 0.1.1

## Logistics

* Added Code of Conduct (CODE_OF_CONDUCT.md) from Contributor Covenant
* Added Contribution Guide (CONTRIBUTING.md) from ggalluvial
* Removed empty vignette (`cubical`), will add in next minor update (likely 0.2.x)

## Bugs

* Fixed memory leak in Cubical Ripser C++ code
* Fixed citation issue in vignette (`vietoris-rips`)
* Removed TDAstats from Suggests to avoid circular dependency in the future
* Fixed issue in old R versions where 2-d matrices are not automatically also of type "array" (cubical() checks)

# ripserr 0.1.0

* Initial release
* Ports Ripser for Vietoris-Rips complex functionality
* Ports Cubical Ripser for cubical complex functionality
