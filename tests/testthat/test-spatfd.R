sites  <- paste0("s", 1:10)
coords <- sim_coords(sites)
dat    <- sim_data(sites, 1)
a      <- spatfd(dat, coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a")

# ================================ OBJETO ======================================
test_that("spatfd() builds the expected object", {
  expect_s3_class(a, "SpatFD")
  expect_named(a, c("scores", "variance", "missing"))
  expect_equal(colnames(a$scores), c("x", "y", "a.PC1", "a.PC2"))
  expect_equal(a$scores[, c("x", "y")], coords)
})

test_that("every form of the input gives the same object", {
  cdf <- data.frame(station = sites, x = coords[, "x"], y = coords[, "y"])
  expect_equal(spatfd(as.matrix(dat), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a"), a)
  expect_equal(spatfd(dat[sample(50), ], coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a"), a)
  expect_equal(spatfd(dat, cdf, id = "station", basis = "fourier", nbasis = 11, nharm = 2, name = "a")$scores,
               a$scores)
})

test_that("spatfd() validates its arguments", {
  expect_error(spatfd(list(1), coords), "'dat' must be a non-empty data frame or matrix")
  expect_error(spatfd(dat, coords[1:5, ], basis = "fourier", nbasis = 11, nharm = 2), "without coordinates: s6")

  same <- coords
  same["s7", ] <- same["s3", ]
  expect_error(spatfd(dat, same, basis = "fourier", nbasis = 11, nharm = 2),
               "Sites with the same coordinates: s3 and s7")
})

# ================================ TIEMPOS =====================================
test_that("dates become days in UTC, with the time of day as a fraction", {
  expect_equal(as_days(as.POSIXct("1970-01-11 06:00:30", tz = "UTC")), 10.25 + 30 / 86400)
  expect_equal(as_days(as.POSIXct("2026-10-25 00:00", tz = "America/Bogota")), as_days(as.Date("2026-10-25")) + 5 / 24)

  # El cambio de horario no repite horas: 01:30 ocurre dos veces en Nueva York el 2026-11-01
  ny <- as.POSIXct("2026-11-01 00:30", tz = "America/New_York") + 3600 * 0:3
  expect_equal(diff(as_days(ny)), rep(1 / 24, 3))
})

# =========================== DATOS FALTANTES ==================================
test_that("a site with missing values is smoothed with its observations", {
  miss <- dat
  miss$s2[c(3, 10, 11, 40)] <- NA
  coefs <- attr(spatfd(miss, coords, basis = "fourier", nbasis = 11, nharm = 2), "internal")$fd$coefs

  # La curva de s2 es la misma que si se suavizara sola sin esos tiempos
  fdpar <- fda::fdPar(fda::create.fourier.basis(c(1, 50), 11), fda::int2Lfd(2), 0.0002)
  alone <- fda::smooth.basis(dat$time[-c(3, 10, 11, 40)], dat$s2[-c(3, 10, 11, 40)], fdpar)$fd
  expect_equal(unname(coefs[, "s2"]), as.vector(alone$coefs))
})

test_that("only the sites without observations are removed", {
  miss <- dat
  miss$s4 <- NA_real_
  expect_message(b <- spatfd(miss, coords, basis = "fourier", nbasis = 11, nharm = 2),
                 "Sites without observations, removed: s4")
  expect_equal(rownames(b$scores), setdiff(sites, "s4"))
})

# ================================ MÉTODOS =====================================
test_that("print(), summary() and plot() work", {
  expect_output(print(summary(a)), "PCA information")

  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(a))
  expect_invisible(plot(a, mode = "pca"))
})
