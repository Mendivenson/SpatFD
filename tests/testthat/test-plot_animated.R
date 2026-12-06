skip_if_not_installed("plotly")
skip_if_not_installed("sf")

sites  <- paste0("s", 1:10)
coords <- sim_coords(sites)
table  <- data.frame(var = "a.PC1", model = "exponential", rango = 0.5, sigma = 30)

a <- spatfd(sim_data(sites, 1), coords, basis = "fourier", nbasis = 11, nharm = 1, name = "a")
p <- predict(spatfd_model(a, model = table), unit_square(), grid_size = 100)

test_that("plot_animated() makes one frame per time, only of the map", {
  fig <- plot_animated(p, times = 5)
  expect_s3_class(fig, "plotly")
  expect_equal(vapply(fig$x$frames, `[[`, character(1), "name"), c("1", "13.25", "25.5", "37.75", "50"))
  expect_equal(fig$x$frames[[1]]$traces, list(0))
})

test_that("plot_animated() validates its arguments", {
  expect_error(plot_animated(p, times = 1), "whole number of at least 2")
  expect_error(plot_animated(p, times = c(0, 10)), "within the times of the curves")
})
