
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ripserr

[![License: GPL
v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![CRAN
version](http://www.r-pkg.org/badges/version/ripserr)](https://CRAN.R-project.org/package=ripserr)
[![CRAN
Downloads](http://cranlogs.r-pkg.org/badges/grand-total/ripserr)](https://CRAN.R-project.org/package=ripserr)

## Overview

ripserr provides R bindings to the
[Ripser](https://doi.org/10.1007/s41468-021-00071-5) and
[CubicalRipser](https://doi.org/10.48550/arXiv.2005.12692) C++ programs
to compute persistent homology (PH) of finite metric spaces and gridded
data. It serves as a convenient and rapid tool for topological data
analysis pipelines.

## Installation

``` r
# install development version
remotes::install_github("tdaverse/ripserr")

# install from CRAN
install.packages("ripserr")
```

## Examples

In addition to ripserr, the examples will use
[tdaunif](https://github.com/tdaverse/tdaunif/) for sampling,
[spatstat.data](https://github.com/spatstat/spatstat.data) for an
example data set, and [TDA](https://github.com/compTAG/r-tda) for
plotting.

``` r
# install.packages("tdaunif")
# install.packages("spatstat.data")
# install.packages("TDA")
library(ripserr)
```

See the documentation for more diverse examples and the titular vignette
for a more detailed treatment of simple examples.

### Vietoris–Rips

`vietoris_rips()` calls [`Ripser`](https://github.com/Ripser/ripser) to
compute PH using the Vietoris-Rips filtration. For example, sample a
point cloud from an embedded torus:

``` r
s <- tdaunif::sample_sphere(dim = 2, n = 120)
pairs(s, asp = 1, pch = 19, cex = .5)
```

<img src="man/figures/README-torus-1.png" alt="" width="70%" style="display: block; margin: auto;" />

The VR filtration recovers topological features at different scales:

``` r
vr <- vietoris_rips(s, max_dim = 2L)
vr
#> PHom object containing persistence data for 156 features.
#> 
#> Contains:
#> * 120 0-dim features
#> * 35 1-dim features
#> * 1 2-dim feature
#> 
#> Filtration parameter: min = 0; max = 1.6639.
```

A persistence barcode tracks the births and deaths of the features of
each dimension:

``` r
TDA::plot.diagram(vr, barcode = TRUE)
```

<img src="man/figures/README-pd-1.png" alt="" width="70%" style="display: block; margin: auto;" />

The sphere itself is detected as the highly persistent degree-0 feature
(connected component), while its spatial enclosure is detected as the
persistent degree-2 feature.

### Cubical

`cubical()` calls
[`CubicalRipser`](https://github.com/shizuo-kaji/CubicalRipser) to
compute PH using cubical filtrations. For example, here are elevation
data for a gorilla habitat:

``` r
hab <- spatstat.data::gorillas.extra$elevation$v
image(hab, asp = 1, col = gray.colors(n = 100, start = 0, end = 1))
```

<img src="man/figures/README-habitat-1.png" alt="" width="70%" style="display: block; margin: auto;" />

The default cubical filtration takes sublevel sets, so features are born
at lower elevations; for these data, we infinitize missing values so
that they neither create nor destroy features:

``` r
hab[is.na(hab)] <- Inf
cub <- cubical(hab)
cub
#> PHom object containing persistence data for 497 features.
#> 
#> Contains:
#> * 383 0-dim features
#> * 114 1-dim features
#> 
#> Filtration parameter: min = 1165; max = 2062.
```

A persistence diagram helps distinguish the features with the strongest
signals:

``` r
TDA::plot.diagram(cub, asp = 1)
```

<img src="man/figures/README-bar-1.png" alt="" width="70%" style="display: block; margin: auto;" />

The highly persistent features represent the two valleys shaded black in
the image.

### Arguments

These functions share their 3 main arguments:

- `x` receives the data on which PH is to be computed.
- `max_dim` specifies the highest degree of PH (dimension of topological
  feature) to be computed.
- `threshold` specifies the extremum (usually maximum) value of the
  filtration parameter in the computation; it may result in censored
  features.

``` r
head(randu)
#>          x        y        z
#> 1 0.000031 0.000183 0.000824
#> 2 0.044495 0.155732 0.533939
#> 3 0.822440 0.873416 0.838542
#> 4 0.322291 0.648545 0.990648
#> 5 0.393595 0.826873 0.418881
#> 6 0.309097 0.926590 0.777664
vietoris_rips(randu, max_dim = 1)
#> PHom object containing persistence data for 576 features.
#> 
#> Contains:
#> * 400 0-dim features
#> * 176 1-dim features
#> 
#> Filtration parameter: min = 0; max = 0.25631.
```

``` r
image(powehi, asp = 1, col = gray.colors(n = 100, start = 0, end = 1))
```

<img src="man/figures/README-arg-cub-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
cubical(powehi, threshold = .1, level_set = "superlevel")
#> PHom object containing persistence data for 12 features.
#> 
#> Contains:
#> * 9 0-dim features (1 censored)
#> * 3 1-dim features (1 censored)
#> 
#> Filtration parameter: min = 0.1098; max = 0.97647.
```

Other arguments, which depend on the program and method, are explained
in the documentation.

### Class

The output `PHom` class is a light wrapper around a data frame and
inherits `data.frame` methods:

``` r
head(vr)
#>   dimension birth      death
#> 1         0     0 0.02722359
#> 2         0     0 0.02754448
#> 3         0     0 0.02869079
#> 4         0     0 0.03129249
#> 5         0     0 0.03777558
#> 6         0     0 0.04913761
subset(vr, dimension == 1)
#> PHom object containing persistence data for 35 features.
#> 
#> Contains:
#> * 35 1-dim features
#> 
#> Filtration parameter: min = 0.23094; max = 0.72693.
```

## Citation

If you use the ripserr package in your work, please consider citing the
following (based on use):

- **General use of ripserr:** Wadhwa RR, Piekenbrock M, Brunson JC,
  Zhang X, Zhang A, Phipps K, Hershkowitz S (2025). ripserr: Calculate
  Persistent Homology with Ripser-Based Engines. R package version
  1.0.0, <https://github.com/tdaverse/ripserr/>.
- **Calculation using Vietoris-Rips filtrations:** Bauer U (2021).
  Ripser: Efficient computation of Vietoris-Rips persistence barcodes.
  arXiv: 1908.02518.
- **Calculation using cubical filtrations:** Kaji S, Sudo T, Ahara K.
  Cubical (2020). Ripser: Software for computing persistent homology of
  image and volume data. arXiv: 2005.12692.

## Contribute

To contribute to ripserr, you can create issues for any bugs/suggestions
on the [issues page](https://github.com/tdaverse/ripserr/issues). You
can also fork the ripserr repository and create pull requests to add
useful features.

## Acknowledgments

The upgrade to Ripser version 1.2.1 (ripserr version 1.0.0) was funded
by [an ISC grant from the R
Consortium](https://r-consortium.org/all-projects/2024-group-1.html#modular-interoperable-and-extensible-topological-data-analysis-in-r).
It was done based on preliminary work by and in collaboration with Sean
Hershkowitz, Alice Zhang, and Kent Phipps, in coordination with Aymeric
Stamm and with guidance from Bertrand Michel and Paul Rosen.
