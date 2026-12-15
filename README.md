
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

``` r
library(ripserr)
```

### Vietoris–Rips

[`Ripser`](https://github.com/Ripser/ripser) computes PH using the
Vietoris-Rips filtration. `vietoris_rips()` calls `Ripser` on `dist`
(distance matrix) objects:

``` r
plot(cmdscale(eurodist), asp = 1)
```

<img src="man/figures/README-vr-dist-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
( euro_vr <- vietoris_rips(eurodist) )
#> PHom object containing persistence data for 24 features.
#> 
#> Contains:
#> * 21 0-dim features
#> * 3 1-dim features
#> 
#> Radius/diameter: min = 0; max = 1281.
head(euro_vr)
#>   dimension birth death
#> 1         0     0   158
#> 2         0     0   172
#> 3         0     0   204
#> 4         0     0   206
#> 5         0     0   269
#> 6         0     0   280
tail(euro_vr)
#>    dimension birth death
#> 19         0     0   676
#> 20         0     0   817
#> 21         0     0   Inf
#> 22         1  1178  1281
#> 23         1   583   724
#> 24         1   460   550
```

`vietoris_rips()` transforms point clouds (matrices and data frames of
coordinates) to `dist` under the euclidean distance:

``` r
plot(quakes[, 1:2], asp = 1)
```

<img src="man/figures/README-vr-matrix-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
( quake_vr <- vietoris_rips(subset(quakes, select = c(lat, long))) )
#> PHom object containing persistence data for 1160 features.
#> 
#> Contains:
#> * 998 0-dim features
#> * 162 1-dim features
#> 
#> Radius/diameter: min = 0; max = 5.7823.
head(quake_vr)
#>   dimension birth death
#> 1         0     0  0.01
#> 2         0     0  0.01
#> 3         0     0  0.01
#> 4         0     0  0.01
#> 5         0     0  0.01
#> 6         0     0  0.01
tail(quake_vr)
#>      dimension      birth      death
#> 1155         1 0.08062258 0.09219544
#> 1156         1 0.07810250 0.08602325
#> 1157         1 0.07810250 0.08000000
#> 1158         1 0.06082763 0.06403124
#> 1159         1 0.06000000 0.06403124
#> 1160         1 0.05000000 0.05000000
```

`vietoris_rips()` applies the Takens embedding to (univariate or
multivariate) time series before computing PH:

``` r
plot(ldeaths)
```

<img src="man/figures/README-vr-ts-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
( lung_death_vr <- vietoris_rips(ldeaths, data_dim = 12) )
#> PHom object containing persistence data for 82 features.
#> 
#> Contains:
#> * 61 0-dim features
#> * 21 1-dim features
#> 
#> Radius/diameter: min = 0; max = 3116.6.
head(lung_death_vr)
#>   dimension birth    death
#> 1         0     0 604.4758
#> 2         0     0 630.9128
#> 3         0     0 681.4066
#> 4         0     0 685.1233
#> 5         0     0 689.3671
#> 6         0     0 697.0215
tail(lung_death_vr)
#>    dimension     birth    death
#> 77         1 1072.8975 1119.322
#> 78         1 1047.1891 1250.020
#> 79         1 1045.2115 1095.322
#> 80         1 1014.6852 1220.864
#> 81         1 1012.5270 1148.769
#> 82         1  982.3212 1016.238
```

### Cubical

[`CubicalRipser`](https://github.com/shizuo-kaji/CubicalRipser) computes
PH using cubical filtrations. `cubical()` calls `CubicalRipser` on
`array` objects:

``` r
image(powehi, asp = 1, col = gray.colors(n = 100, start = 0, end = 1))
```

<img src="man/figures/README-cub-array-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
( powehi_cub <- cubical(powehi) )
#> PHom object containing persistence data for 639 features.
#> 
#> Contains:
#> * 417 0-dim features
#> * 222 1-dim features
#> 
#> Radius/diameter: min = 0.015686; max = 0.98431.
head(powehi_cub)
#>   dimension      birth      death
#> 1         0 0.01960784 0.02352941
#> 2         0 0.01960784 0.02352941
#> 3         0 0.01960784 0.02352941
#> 4         0 0.01960784 0.02352941
#> 5         0 0.01960784 0.02352941
#> 6         0 0.01960784 0.02352941
tail(powehi_cub)
#>     dimension      birth      death
#> 634         1 0.02352941 0.02745098
#> 635         1 0.02352941 0.02745098
#> 636         1 0.02352941 0.02745098
#> 637         1 0.02352941 0.02745098
#> 638         1 0.02352941 0.02745098
#> 639         1 0.02352941 0.02745098
```

`cubical()` treats univariate time series as functions over a
1-dimensional grid:

``` r
plot(AirPassengers)
```

<img src="man/figures/README-cub-ts-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
air_passengers_cub <- cubical(AirPassengers)
head(air_passengers_cub)
#>   dimension birth death
#> 1         0   115   118
#> 2         0   121   132
#> 3         0   125   141
#> 4         0   112   148
#> 5         0   114   170
#> 6         0   163   178
tail(air_passengers_cub)
#>    dimension birth death
#> 26         0   391   417
#> 27         0   305   467
#> 28         0   310   505
#> 29         0   362   559
#> 30         0   390   622
#> 31         0   104   Inf
```

`cubical()` can also compute PH for superlevel set filtrations and use
T- rather than V-constructions:

``` r
image(volcano, asp = 1, col = terrain.colors(n = 100))
```

<img src="man/figures/README-cub-args-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
( volcano_cub <- cubical(volcano, construction = "T", sublevel = FALSE) )
#> PHom object containing persistence data for 6 features.
#> 
#> Contains:
#> * 5 0-dim features
#> * 1 1-dim feature
#> 
#> Radius/diameter: min = 108; max = 176.
as.data.frame(volcano_cub)
#>   dimension birth death
#> 1         0   180   176
#> 2         0   170   169
#> 3         0   170   166
#> 4         0   108   107
#> 5         0   195  -Inf
#> 6         1   168   148
```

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
#> Radius/diameter: min = 0; max = 0.25631.
```

``` r
image(sagAstar, asp = 1, col = gray.colors(n = 100, start = 0, end = 1))
```

<img src="man/figures/README-arg-cub-1.png" alt="" width="70%" style="display: block; margin: auto;" />

``` r
cubical(sagAstar, threshold = .1, sublevel = FALSE)
#> PHom object containing persistence data for 10 features.
#> 
#> Contains:
#> * 9 0-dim features (2 censored)
#> * 1 1-dim feature (1 censored)
#> 
#> Radius/diameter: min = 0.10196; max = 0.99216.
```

Other arguments, which depend on the program and method, are explained
in the documentation.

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
