# Datos simulados: una columna 'time' y una curva por sitio
sim_data <- function(sites, seed, time = 1:50) {
  set.seed(seed)
  dat <- data.frame(time = time)
  for (s in sites) {
    dat[[s]] <- rnorm(1, 5) * sin(2 * pi * (1:50) / 50) + rnorm(1) * cos(2 * pi * (1:50) / 50) + rnorm(50, sd = 0.1)
  }
  dat
}

# Sitios al azar en el cuadrado unitario
sim_coords <- function(sites, xmax = 1) {
  set.seed(1)
  coords <- cbind(x = runif(length(sites), 0, xmax), y = runif(length(sites)))
  rownames(coords) <- sites
  coords
}

unit_square <- function() {
  sf::st_sfc(sf::st_polygon(list(rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1), c(0, 0)))))
}

# Modelo de corregionalización ajustado por gstat para los primeros scores
fit_lmc <- function(a, b) {
  g <- to_gstat(a, b, pcs = setNames(c(1, 1), c(attr(a, "name"), attr(b, "name"))))
  suppressWarnings(gstat::fit.lmc(gstat::variogram(g), g, gstat::vgm(1, "Exp", 0.5, nugget = 0.1),
                                  fit.method = 6, correct.diagonal = 1.01))
}
