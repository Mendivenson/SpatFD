# Estaciones solo en la mitad izquierda del cuadrado unitario
sites  <- paste0("s", 1:8)
coords <- sim_coords(sites, xmax = 0.4)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "a")
model <- spatfd_model(a, model = list(a.PC1 = gstat::vgm(20, "Exp", 0.3, nugget = 1),
                                      a.PC2 = gstat::vgm(2, "Exp", 0.3)))

# 'b' comparte cinco estaciones con 'a' y tiene tres más
sites_b  <- c(sites[1:5], paste0("t", 1:3))
coords_b <- rbind(coords[1:5, ], cbind(x = c(0.1, 0.3, 0.2), y = c(0.15, 0.55, 0.85)))
rownames(coords_b) <- sites_b

b  <- spatfd(sim_data(sites_b, 2), coords_b, basis = "fourier", nbasis = 11, nharm = 2, name = "b")
ab <- spatfd_model(a, b, model = list(a.PC1 = gstat::vgm(20, "Exp", 0.3, nugget = 1),
                                      a.PC2 = gstat::vgm(2, "Exp", 0.3, nugget = 0.1),
                                      b.PC1 = gstat::vgm(15, "Exp", 0.3, nugget = 1),
                                      b.PC2 = gstat::vgm(2, "Exp", 0.3, nugget = 0.1),
                                      a.PC1.b.PC1 = gstat::vgm(10, "Exp", 0.3),
                                      a.PC2.b.PC2 = gstat::vgm(1, "Exp", 0.3)))

targets    <- as.matrix(expand.grid(x = seq(0, 1, 0.1), y = seq(0, 1, 0.1)))
candidates <- as.matrix(expand.grid(x = seq(0.05, 0.95, 0.15), y = seq(0.05, 0.95, 0.15)))
t          <- check_newcoords(targets, c("x", "y"))

systems_of <- function(m, method) {
  systems <- get_compiled(m)[[method]]
  if (method == "lambda") systems$systems else systems
}

# ============================= LO QUE SE MINIMIZA =============================
test_that("the total variance is the sum of the prediction variances of every variable", {
  for (method in c("scores", "lambda")) {
    pred <- suppressMessages(predict(ab, targets, method = method))
    expect_equal(design_variance(systems_of(ab, method), candidates[0, , drop = FALSE], t),
                 sum(pred$a$var) + sum(pred$b$var), info = method)
  }
})

test_that("the fast variance of a design is the exact one", {
  for (m in list(model, ab)) {
    for (method in c("scores", "lambda")) {
      systems <- systems_of(m, method)
      cache   <- design_cache(systems, candidates, t)
      expect_equal(cache$value(c(3L, 40L)), design_variance(systems, candidates[c(3, 40), ], t), info = method)

      # Agregar cada candidato a la vez da lo mismo que evaluarlos uno por uno
      added <- cache$add(3L)
      for (i in c(1L, 49L)) {
        expect_equal(added[i], design_variance(systems, candidates[c(3, i), ], t), info = paste(method, i))
      }
      expect_true(is.infinite(added[3]))
    }
  }
})

# ============================== LA BÚSQUEDA ===================================
test_that("optimal_design() reports the variance of the design it returns", {
  design <- optimal_design(ab, k = 2, targets = targets, candidates = candidates)

  expect_s3_class(design, "SpatFDdesign")
  expect_equal(dim(design$new_stations), c(2, 2))
  expect_equal(design$variance$stations[1], 11)                # Las de las dos variables, sin repetir
  expect_false(is.unsorted(rev(design$variance$total)))        # Cada estación y cada intercambio la bajan
  expect_equal(design_variance(systems_of(ab, "scores"), design$new_stations, t),
               design$variance$total[4])
})

test_that("the first station goes where the prediction is worst", {
  design <- optimal_design(model, k = 1, targets = targets, candidates = rbind(c(0.2, 0.5), c(0.9, 0.5)))
  expect_equal(unname(design$new_stations[1, ]), c(0.9, 0.5))
})

# ============================== ARGUMENTOS ====================================
test_that("optimal_design() validates its arguments", {
  expect_error(optimal_design(model, k = 0, targets = targets), "'k' must be")
  expect_error(optimal_design(model, k = 3, targets = targets, candidates = candidates[1:2, ]),
               "cannot be greater than the number of candidates \\(2\\)")

  # Un candidato sobre una estación existente se descarta
  design <- optimal_design(model, k = 1, targets = targets, candidates = rbind(coords["s1", ], c(0.9, 0.5)))
  expect_equal(nrow(attr(design, "candidates")), 1)
})

# ================================ MÉTODOS =====================================
test_that("print() and plot() work", {
  design <- optimal_design(model, k = 2, targets = targets, candidates = candidates)
  expect_output(print(design), "Optimal design")

  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(design))
})
