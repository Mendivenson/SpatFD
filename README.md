# SpatFD

**Functional Geostatistics: Univariate and Multivariate Functional Spatial Prediction and Optimal Sampling**

[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)](https://github.com/Mendivenson/SpatFD)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)
[![Status](https://img.shields.io/badge/status-active%20development-orange.svg)](https://github.com/Mendivenson/SpatFD)

> **Under active development.** This repository holds the redesign of SpatFD. The stable release is
> on [CRAN](https://cran.r-project.org/package=SpatFD) and the original repository is
> [mpbohorquezc/SpatFD-Functional-Geostatistics](https://github.com/mpbohorquezc/SpatFD-Functional-Geostatistics).

## Description

SpatFD extends geostatistics from scalar data to functional data: each site carries a whole curve
instead of a single value. Observed curves are smoothed and represented through their empirical
functional principal components, so that the spatial prediction of curves reduces to the spatial
modelling of the score components.

The package provides exploratory tools, functional kriging and cokriging, leave-one-out
cross-validation and spatial optimal sampling. Functional predictors minimize, and report, the
prediction error variance.

The geostatistical modelling of the scores is decoupled from the package: scores are exported to
`gstat`, the variograms are fitted there (or with any other tool), and the fitted models are brought
back into a common representation used for prediction.

## Installation

The development version can be installed from GitHub:

```r
# install.packages("remotes")
remotes::install_github("Mendivenson/SpatFD")
```

Fitting variograms requires `gstat`, and predicting over maps requires `sf`.

## Overview

| Function | Class | Purpose |
|:---------|:------|:--------|
| `spatfd()` | `SpatFD` | Smooths the curves of one variable and computes their functional principal components. |
| `to_gstat()` | `gstat` | Exports the scores of one or several variables to fit their variograms with `gstat`. |
| `spatfd_model()` | `SpatFDmodel` | Joins one or several `SpatFD` objects with the fitted variogram models (`gstat` models, a table of parameters or functions of distance). |
| `predict()` | `SpatFDpred` | Ordinary functional kriging (one variable) or cokriging (several variables with cross-variograms), at new sites or over an `sf` map. Methods `"scores"` and `"lambda"`. |
| `leave_one_out()` | `SpatFDloo` | Compares models and methods by leaving one site out at a time. |
| `optimal_design()` | `SpatFDdesign` | Chooses the `k` new stations that minimize the total prediction variance over a region. |
| `models()`, `availablemodels()` | | Catalog of variogram models. |

Every class has `print()` and `plot()` methods; `SpatFD` and `SpatFDmodel` also have `summary()`.

Included datasets: `air_mexico` (PM10 and NO2 in Mexico City), `air_bogota` (PM10 in Bogotá) and
`vowels`.

## Example

Prediction of PM10 and NO2 curves in Mexico City. The two pollutants are not measured at the same
stations.

```r
library(SpatFD)
library(gstat)
data(air_mexico)

# 1. Functional data: smoothing and functional principal components, one variable at a time
pm10 <- spatfd(pm10_mexico, coords = coords_pm10_mexico,
               basis = 'fourier', nbasis = 21, lambda = 0.000001,
               nharm = 2, name = 'PM10')
no2  <- spatfd(no2_mexico, coords = coords_no2_mexico,
               basis = 'fourier', nbasis = 21, lambda = 0.000001,
               nharm = 2, name = 'NO2')

summary(pm10)
plot(pm10)                  # Smoothed curves
plot(pm10, mode = 'pca')    # Principal components

# 2. Variograms of the scores, fitted with gstat (linear model of coregionalization)
g       <- to_gstat(pm10, no2, pcs = c(PM10 = 2, NO2 = 1))
inicial <- vgm(1, 'Exp', 12000, nugget = 1)
ajuste  <- fit.lmc(variogram(g), g, inicial, fit.method = 6, correct.diagonal = 1.01)

# 3. Model: variables + fitted variograms
modelo <- spatfd_model(pm10, no2, model = ajuste)
summary(modelo)
plot(modelo)                # Empirical and fitted variograms

# 4. Functional cokriging at new sites and over a map
sitios <- data.frame(X = c(482000, 490000, 500000),
                     Y = c(2140000, 2155000, 2170000),
                     row.names = c('norte', 'centro', 'sur'))

prediccion <- predict(modelo, sitios, method = 'scores')
prediccion
plot(prediccion, variable = 'PM10')

mapa <- predict(modelo, map_mexico, variable = 'PM10', method = 'lambda', grid_size = 2000)
plot(mapa, time = 100)      # Prediction and its variance

# 5. Leave-one-out cross-validation: with and without cross-variograms
sin_cruzados <- spatfd_model(pm10, no2,
                             model = ajuste$model[c('PM10.PC1', 'PM10.PC2', 'NO2.PC1')])
validacion   <- leave_one_out(con_cruzados = modelo, sin_cruzados = sin_cruzados)
validacion
plot(validacion, variable = 'PM10')

# 6. Optimal spatial design: 3 new stations measuring PM10 and NO2
set.seed(1)
diseno <- optimal_design(modelo, k = 3, targets = map_mexico, candidate_size = 10000)
diseno
plot(diseno)
```

## Roadmap

### Done

- [x] Functional data handling (`spatfd()`), including missing values and dates.
- [x] Export of the scores to `gstat` and translation of fitted models (`to_gstat()`, `spatfd_model()`).
- [x] Univariate and multivariate prediction (ordinary kriging and cokriging) with its own solver.
- [x] Methods `"scores"` and `"lambda"`, at new sites and over maps.
- [x] Leave-one-out cross-validation.
- [x] Optimal spatial design, univariate and multivariate.

### Pending

- [ ] **Simulation** of spatially correlated functional data, conditional and unconditional.
- [ ] **Classification** (supervised) of spatially correlated functional data.
- [ ] **Animated plots** of predictions over a map. `plot_animated()` exists as an experimental
      function, but its results still need to be checked against the static maps.
- [ ] Anisotropic variogram models.
- [ ] Vignettes.

## Further reading

- [Geostatistical Functional Data Analysis: Theory and Methods](https://onlinelibrary.wiley.com/doi/book/10.1002/9781119387916)
- [Optimal sampling for spatial prediction of functional data](https://link.springer.com/article/10.1007/s10260-015-0340-9)
- [Multivariate functional random fields: prediction and optimal sampling](https://link.springer.com/article/10.1007/s00477-016-1266-y)

## References

- Bohorquez, M., Giraldo, R., & Mateu, J. (2016). Optimal sampling for spatial prediction of
  functional data. *Statistical Methods & Applications*, 25(1), 39–54.
- Bohorquez, M., Giraldo, R., & Mateu, J. (2017). Multivariate functional random fields:
  prediction and optimal sampling. *Stochastic Environmental Research and Risk Assessment*, 31,
  53–70.
- Bohorquez, M., Giraldo, R., & Mateu, J. (2021). *Geostatistical Functional Data Analysis:
  Theory and Methods*. John Wiley & Sons, Chichester, UK. ISBN 978-1-119-38784-8.

## License

This package is free and open source software, licensed under
[GPL-3](https://www.gnu.org/licenses/gpl-3.0.en.html).
