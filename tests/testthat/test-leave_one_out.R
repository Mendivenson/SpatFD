sites  <- paste0("s", 1:10)
coords <- sim_coords(sites)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a")
b <- spatfd(sim_data(sites[1:7], 2), coords, basis = "fourier", nbasis = 11, nharm = 1, name = "b")

exponential <- spatfd_model(a, model = list(a.PC1 = gstat::vgm(20, "Exp", 0.4, nugget = 1),
                                            a.PC2 = gstat::vgm(2, "Exp", 0.4)))
both        <- spatfd_model(a, b, model = list(a.PC1 = gstat::vgm(20, "Exp", 0.4, nugget = 1),
                                               b.PC1 = gstat::vgm(5, "Exp", 0.4, nugget = 1)))

# ================================ SALIDA ======================================
test_that("every variable is validated, each with its own models", {
  loo <- leave_one_out(exponential, both)
  expect_s3_class(loo, "SpatFDloo")
  expect_named(loo$summary, c("a", "b"))
  expect_equal(nrow(loo$summary$a), 4)                         # 2 modelos x 2 métodos
  expect_equal(unique(loo$summary$b$model), "both")            # Solo 'both' tiene a b
  expect_equal(nrow(loo$errors$b), 7 * 2)
})

# ============================ CADA PARTICIÓN ==================================
test_that("the error of a site is the prediction made without it", {
  loo <- leave_one_out(exponential, method = "scores")

  fold <- spatfd_model(refit_without(get_model_data(exponential)$a, "s4"),
                       model = get_compiled(exponential)$input)
  p    <- predict(fold, coords["s4", , drop = FALSE])
  obs  <- fda::eval.fd(1:50, get_fd(a))[, 4]

  expect_equal(unname(loo$pred$a$exponential.scores[, "s4"]), unname(p$a$pred[, 1]))
  expect_equal(loo$errors$a$error[loo$errors$a$site == "s4"], sqrt(mean((obs - p$a$pred[, 1])^2)))
})

test_that("the components keep the sign of the whole analysis", {
  copy    <- get_model_data(exponential)$a
  without <- refit_without(copy, "s4")

  # Una componente con el signo cambiado vuelve a su signo
  flipped <- without
  internal <- attr(flipped, "internal")
  internal$pca$harmonics$coefs[, 1] <- -internal$pca$harmonics$coefs[, 1]
  internal$pca$scores[, 1]          <- -internal$pca$scores[, 1]
  attr(flipped, "internal") <- internal
  flipped$scores[, "a.PC1"] <- -flipped$scores[, "a.PC1"]

  aligned <- align_signs(flipped, copy)
  expect_equal(aligned$scores, without$scores)
})

# ================================ MÉTODOS =====================================
test_that("print() and plot() work", {
  loo <- leave_one_out(exponential, both, method = "scores")
  expect_output(print(loo), "Leave-one-out cross-validation")

  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(suppressMessages(plot(loo)))
})
