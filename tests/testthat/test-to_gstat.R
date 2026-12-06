# Dos variables con estaciones distintas
sites  <- paste0("s", 1:12)
coords <- sim_coords(sites)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 3, name = "a")
b <- spatfd(sim_data(sites[1:8], 2), coords, basis = "fourier", nbasis = 11, nharm = 2, name = "b")

test_that("to_gstat() exports each score with the sites of its variable", {
  g <- to_gstat(a, b)
  expect_s3_class(g, "gstat")
  expect_equal(names(g$data), c("a.PC1", "a.PC2", "a.PC3", "b.PC1", "b.PC2"))
  expect_equal(nrow(g$data$b.PC1$data), 8)
  expect_equal(unname(g$data$a.PC2$data$a.PC2), unname(a$scores[, "a.PC2"]))

  expect_equal(names(to_gstat(b, a, pcs = c(a = 1, b = 1))$data), c("b.PC1", "a.PC1"))
})

test_that("to_gstat() validates its arguments", {
  expect_error(to_gstat(a, a), "Several objects are named 'a'")
  expect_error(to_gstat(a, pcs = c(a = 4)), "Invalid for: a \\(3 components\\)")
})
