sites  <- paste0("s", 1:12)
coords <- sim_coords(sites)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a")
b <- spatfd(sim_data(sites[1:8], 2), coords, basis = "fourier", nbasis = 11, nharm = 1, name = "b")

direct <- list(a.PC1 = gstat::vgm(20, "Exp", 0.4, nugget = 1),
               a.PC2 = gstat::vgm(2, "Sph", 0.6))
m <- spatfd_model(a, model = direct)

new <- cbind(x = c(0.2, 0.7, 0.5), y = c(0.5, 0.5, 0.1))
rownames(new) <- c("n1", "n2", "n3")
new_sp <- as.data.frame(new)
sp::coordinates(new_sp) <- ~ x + y

# ============================ CONTRA gstat ====================================
test_that("the scores are kriged as gstat does", {
  k <- krige_scores(m, new)
  g <- to_gstat(a)
  for (id in c("a.PC1", "a.PC2")) {
    ref <- gstat::krige(stats::as.formula(paste(id, "~ 1")), g$data[[id]]$data, new_sp,
                        model = direct[[id]], debug.level = 0)
    expect_equal(unname(k$pred[, id]), ref$var1.pred, info = id)
    expect_equal(unname(k$variance[, id]), ref$var1.var, info = id)
  }
})

test_that("the scores are cokriged as gstat does, with sites of their own", {
  fit <- fit_lmc(a, b)
  k   <- krige_scores(spatfd_model(a, b, model = fit), new)
  ref <- suppressMessages(predict(fit, new_sp, debug.level = 0))
  for (id in c("a.PC1", "b.PC1")) {
    expect_equal(unname(k$pred[, id]), ref[[paste0(id, ".pred")]], info = id)
    expect_equal(unname(k$variance[, id]), ref[[paste0(id, ".var")]], info = id)
  }
})

test_that("large variograms do not make the system singular", {
  # Scores de miles: variogramas del orden de 10^7 frente a las restricciones (unos)
  dat <- sim_data(sites, 1)
  dat[, -1] <- dat[, -1] * 1000
  big   <- spatfd(dat, coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a")
  model <- list(a.PC1 = gstat::vgm(2e7, "Exp", 0.4, nugget = 1e6),
                a.PC2 = gstat::vgm(2e6, "Sph", 0.6))
  k <- krige_scores(spatfd_model(big, model = model), new)
  g <- to_gstat(big)
  for (id in c("a.PC1", "a.PC2")) {
    ref <- gstat::krige(stats::as.formula(paste(id, "~ 1")), g$data[[id]]$data, new_sp,
                        model = model[[id]], debug.level = 0)
    expect_equal(unname(k$pred[, id]), ref$var1.pred, info = id)
    expect_equal(unname(k$variance[, id]), ref$var1.var, info = id)
  }
})

# ============================== CURVAS ========================================
test_that("predict() rebuilds the curves from the predicted scores", {
  p   <- predict(m, new)
  k   <- krige_scores(m, new)
  pca <- get_pca(get_model_data(m)$a)

  expect_s3_class(p, "SpatFDpred")
  curve <- fda::eval.fd(1:50, pca$meanfd) + fda::eval.fd(1:50, pca$harmonics) %*% k$pred["n2", ]
  expect_equal(unname(p$a$pred[, "n2"]), as.vector(curve))
  expect_equal(unname(p$a$var), unname(rowSums(k$variance)))
})

test_that("without a nugget the method lambda reproduces an observed curve", {
  exact <- spatfd_model(a, model = list(a.PC1 = gstat::vgm(20, "Exp", 0.4), a.PC2 = gstat::vgm(2, "Sph", 0.6)))
  p <- predict(exact, coords["s3", , drop = FALSE], method = "lambda")
  expect_equal(unname(p$a$pred[, 1]), as.vector(fda::eval.fd(1:50, get_fd(a))[, 3]))
  expect_equal(unname(p$a$var), 0, tolerance = 1e-8)
})

# ============================== ARGUMENTOS ====================================
test_that("newcoords are matched by name or by position", {
  expect_equal(unname(predict(m, unname(new))$a$pred), unname(predict(m, new)$a$pred))
  expect_equal(predict(m, new[, c("y", "x")])$a$pred, predict(m, new)$a$pred)
  expect_error(predict(m, cbind(lon = 1, lat = 2)), "must have the coordinates of the model")
})

# ================================ MÉTODOS =====================================
test_that("print() and plot() work, also over a map", {
  skip_if_not_installed("sf")
  p    <- predict(m, new)
  pmap <- predict(m, unit_square(), grid_size = 100)
  expect_output(print(p), "Predicted curves at 3 sites")

  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(p))
  expect_invisible(plot(pmap, time = 10))
})
