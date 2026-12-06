sites  <- paste0("s", 1:12)
coords <- sim_coords(sites)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 3, name = "a")
b <- spatfd(sim_data(sites[1:8], 2), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "b")

direct <- list(a.PC1 = gstat::vgm(20, "Exp", 0.4, nugget = 1),
               a.PC2 = gstat::vgm(2, "Sph", 0.6))

# ============================ FORMAS DE ENTRADA ===============================
test_that("gstat models, a data frame and functions build the same model", {
  table <- data.frame(var   = c("a.PC1", "a.PC1", "a.PC2"),
                      model = c("nugget", "exponential", "spherical"),
                      rango = c(NA, 0.4, 0.6),
                      sigma = c(1, 20, 2))
  functions <- list(a.PC1 = function(x) 1 * (x > 0) + 20 * (1 - exp(-x / 0.4)),
                    a.PC2 = function(x) ifelse(x < 0.6, 2 * (1.5 * x / 0.6 - 0.5 * (x / 0.6)^3), 2))

  D  <- as.matrix(dist(coords))
  m1 <- spatfd_model(a, model = direct)
  expect_s3_class(m1, "SpatFDmodel")
  expect_equal(m1$variograms$sill, c(21, 2))

  for (m in list(spatfd_model(a, model = table), spatfd_model(a, model = functions))) {
    for (id in c("a.PC1", "a.PC2")) expect_equal(pair_variogram(m, id, id)(D), pair_variogram(m1, id, id)(D))
    expect_equal(m$variograms$sill, c(21, 2))                    # La meseta de una función es f(Inf)
  }
})

test_that("a fitted gstat object builds the model, with cross-variograms", {
  m <- spatfd_model(a, b, model = fit_lmc(a, b))
  expect_setequal(m$variograms$variogram, c("a.PC1", "b.PC1", "a.PC1.b.PC1"))
  expect_equal(unname(m$variance[, "no. PC"]), c(1, 1))
})

test_that("the sill of a function is searched in cascade", {
  sill <- function(f) spatfd_model(a, model = list(a.PC1 = f))$variograms$sill
  expect_true(is.na(sill(function(x) 2 * x)))

  # Límite numérico: sin(Inf) no está definido, pero el modelo wave converge
  wave <- function(x) ifelse(x == 0, 0, 2 * (1 - sin(pi * x / 0.3) / (pi * x / 0.3)))
  expect_message(expect_equal(sill(wave), 2), "limit at large distances")

  # Oscilación acotada: el promedio
  periodic <- function(x) 2 * (1 - cos(2 * pi * x / 0.3)) + (1 - cos(4 * pi * x / 0.3))
  expect_message(expect_equal(function_sill(periodic, "p", 1), 3, tolerance = 0.01), "oscillates")
})

# ============================== VALIDACIÓN ====================================
test_that("an invalid model is stopped when it is built", {
  periodic <- function(x) 2 * (1 - cos(2 * pi * x / 0.3))
  expect_error(suppressMessages(spatfd_model(a, model = list(a.PC1 = periodic))), "The model is not valid")

  # Una meseta parcial cruzada imposible solo en la estructura exponencial
  lmc <- list(a.PC1 = gstat::vgm(1, "Exp", 0.5, nugget = 1), b.PC1 = gstat::vgm(1, "Exp", 0.5, nugget = 1),
              a.PC1.b.PC1 = gstat::vgm(2, "Exp", 0.5, nugget = 0))
  expect_error(spatfd_model(a, b, model = lmc), "The model is not valid")
})

test_that("the ids must match the scores of the objects", {
  expect_error(spatfd_model(a, model = list(c.PC1 = gstat::vgm(1, "Exp", 1))),
               "do not match the scores of the objects: c.PC1")
  expect_error(spatfd_model(a, model = list(a.PC2 = gstat::vgm(1, "Exp", 1))), "without gaps. Found: PC2")

  # Los ids cruzados se leen en cualquier orden y con puntos en los nombres
  pm <- spatfd(sim_data(sites, 3), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "PM2.5")
  m  <- spatfd_model(a, pm, model = list(a.PC1 = gstat::vgm(1, "Exp", 1), PM2.5.PC1 = gstat::vgm(1, "Exp", 1),
                                         PM2.5.PC1.a.PC1 = gstat::vgm(0.5, "Exp", 1)))
  expect_equal(m$variograms$type, c("direct", "direct", "cross"))
})

# ============================ COPIAS TRUNCADAS ================================
test_that("the model keeps each variable with its first K components", {
  copy <- get_model_data(spatfd_model(a, model = direct[1]))$a
  expect_equal(colnames(copy$scores), c("x", "y", "a.PC1"))
  expect_equal(ncol(get_pca(copy)$harmonics$coefs), 1)
})

# ================================ MÉTODOS =====================================
test_that("print() and plot() work", {
  m1 <- spatfd_model(a, b, model = fit_lmc(a, b))
  m2 <- spatfd_model(a, model = direct)
  expect_output(print(m2), "Variograms")

  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(m1))
  expect_invisible(plot(m1, m2, cutoff = 0.8))
})
