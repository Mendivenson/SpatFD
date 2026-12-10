# ========================== MÉTODOS DE SpatFDdesign ===========================

#' Print and plot a SpatFDdesign object
#'
#' `print()` shows the new stations and how the total prediction variance
#' decreased. `plot()` draws the candidates as light empty circles, the existing stations in
#' black, the new stations in red, numbered in the order they were added, and,
#' when the targets were given as a map, the map.
#'
#' @param x An object of class `SpatFDdesign`, as returned by
#'   [optimal_design()].
#' @param main Title of the plot.
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
#' @name SpatFDdesign-print
#' @export
print.SpatFDdesign <- function(x, ...){
  cat('\n------------- Optimal design -------------\n')
  cat(if (length(attr(x, 'variable')) > 1) 'Variables: ' else 'Variable: ',
      paste(attr(x, 'variable'), collapse = ', '), ' - Method: ', attr(x, 'method'), ' (ordinary kriging)\n', sep = '')
  cat('\nNew stations:\n')
  print(x$new_stations)
  cat('\nTotal prediction variance over the', nrow(attr(x, 'targets')), 'target points:\n')
  print(x$variance, row.names = FALSE, digits = 6)
  cat('------------------------------------------\n\n')
  invisible(x)
}

#' @rdname SpatFDdesign-print
#' @export
plot.SpatFDdesign <- function(x, main = NULL, ...){
  if (is.null(main)) main <- paste0('Optimal design: ', nrow(x$new_stations), ' new stations')

  stations   <- attr(x, 'stations')
  candidates <- attr(x, 'candidates')
  targets    <- attr(x, 'targets')
  map        <- attr(x, 'map')

  old <- par(ask = FALSE)
  on.exit(par(old), add = TRUE)

  everything <- rbind(stations, candidates, targets)
  plot(everything, type = 'n', asp = 1, xlab = colnames(stations)[1], ylab = colnames(stations)[2], main = main)

  # Sin mapa, los puntos objetivo se marcan; con mapa, el mapa los representa
  if (is.null(map)) {
    points(targets, pch = 3, cex = 0.5, col = 'grey70')
  } else {
    plot(sf::st_geometry(map), add = TRUE, border = 'grey50')
  }

  # LEGIBILIDAD: Las candidatas pueden ser miles: círculos vacíos y
  # translúcidos, de fondo. Las estaciones van encima, rellenas y con borde
  # blanco para que se distingan sobre las candidatas
  candidate <- grDevices::adjustcolor('grey20', alpha.f = 0.3)
  points(candidates, pch = 1, cex = 0.45, col = candidate)
  points(stations, pch = 21, bg = 'black', col = 'white', cex = 1.2, lwd = 1.2)
  points(x$new_stations, pch = 21, bg = 'red', col = 'white', cex = 1.6, lwd = 1.5)
  text(x$new_stations, labels = seq_len(nrow(x$new_stations)), pos = 3, col = 'red', font = 2)

  legend('topright', bty = 'n', cex = 0.85, pch = c(21, 21, 1), col = c('white', 'white', candidate),
         pt.bg = c('black', 'red', NA), pt.cex = c(1.2, 1.6, 0.8),
         legend = c('existing stations', 'new stations', 'candidates'))

  invisible(x)
}
