library(GeoNonStat)
set.seed(2)
hex_angles <- pi / 2 + seq(0, 2 * pi, length.out = 7)
hexagon <- cbind(cos(hex_angles), sin(hex_angles))

n_locs <- 50000
locs <- cbind(runif(3 * n_locs, -1, 1), runif(3 * n_locs, -1, 1))
in_hex <- function(xy, radius = 1) {
  x <- abs(xy[, 1]); y <- abs(xy[, 2])
  x <= radius * sqrt(3) / 2 & y <= radius - x / sqrt(3)
}
locs <- locs[in_hex(locs, radius = .97), ][seq_len(n_locs), ]


vecchia <- createVecchia(locs, m = 10)
# the range grows from left to right: the field is non-stationary
range_X <- data.frame(x = vecchia$observed_locs[, 1])
simulator <- createGnsSimulator(
  vecchia_approx = vecchia,
  range_X = range_X,
  anisotropic = TRUE,
  matern_smoothness = 1.5
)
params <- createGnsSimulatorParameters(
  simulator,
  range_intercept = log(.1),   # range at the center of the hexagon
  noise_intercept = -10,        # (almost) no noise
  field_log_var = 0,
  verbose = FALSE
)
params$range_X_coeff[2, 1] <- 1    # effect of x on the log-range
params$range_X_coeff[2, 2] <- 1    # effect of x on the log-range
params$range_X_coeff[1, 3] <- 1    # anisotropy
field_data <- simulateGnsData(simulator, params, num_threads = 1)
locs <- field_data$observed$locs
field <- field_data$observed$observed_field

# dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
# png("man/figures/logo.png", width = 1040, height = 1200, res = 300, bg = "transparent")
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(-.87, .87), ylim = c(-1, 1), asp = 1,
     axes = FALSE, xlab = NA, ylab = NA)
polygon(hexagon, col = "white", border = NA)
plotPointillistPainting(locs, field, add = TRUE, alpha = TRUE, cex = 6)
text(0, 0, "GeoNonStat", cex = 3, font = 2, col = "#222222")
polygon(hexagon * .985, border = "#222222", lwd = 4)
# dev.off()
