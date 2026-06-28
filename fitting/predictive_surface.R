library(geoR)
library(parallel)
library(raster)

load('posteriors.RData')

df             <- read.csv("data/measured_soil_data_filled.csv")
df$landuse     <- ifelse(df$landuse == "X", "F", df$landuse)
X              <- df$soc
lu_wetland     <- as.integer(df$landuse == "W")  # baseline = Forest
lu_pasture     <- as.integer(df$landuse == "P")
D              <- cbind(1, df$lat, df$long, df$elevation,
                        df$lat * df$elevation, df$long * df$elevation,
                        lu_wetland, lu_pasture)
dist_matrix    <- as.matrix(dist(cbind(df$long, df$lat)))
n              <- nrow(D)
mean_elevation <- mean(df$elevation, na.rm = TRUE)

nu <- 2.0

# Load all TIF tiles once at startup so get_elevation doesn't re-open files
elev_tiles <- lapply(
  list.files("elevation_data", pattern = "\\.tif$", full.names = TRUE),
  raster::raster
)

get_elevation <- function(long, lat) {
  pt <- sp::SpatialPoints(cbind(long, lat))
  for (r in elev_tiles) {
    val <- raster::extract(r, pt)
    if (!is.na(val)) return(as.numeric(val))
  }
  return(mean_elevation)
}

computeMaternMatrix <- function(phi, nu) {
  R <- matrix(0, n, n)

  pos <- dist_matrix > 0
  r_phi <- dist_matrix[pos] / phi

  term1 <- 2^(1 - nu) / gamma(nu)
  term2 <- (r_phi)^nu
  term3 <- besselK(r_phi, nu)

  R[pos] <- term1 * term2 * term3
  diag(R) <- 1

  # Explicitly force replicate coordinates (dist == 0) to have a correlation of 1
  R[dist_matrix == 0] <- 1
  return(R)
}

computeV <- function(phi, nu, theta) {
  R <- computeMaternMatrix(phi, nu)
  return(theta * R + (1 - theta) * diag(1, n))
}

computeMaternCorrFromPoint <- function(phi, nu, long, lat) {
  d <- sqrt((df$long - long)^2 + (df$lat - lat)^2)

  p     <- numeric(n)
  pos   <- d > 0
  r_phi <- d[pos] / phi

  term1 <- 2^(1 - nu) / gamma(nu)
  p[pos]  <- term1 * (r_phi)^nu * besselK(r_phi, nu)
  p[!pos] <- 1

  return(p)
}

get_model_predictions <- function(point_grid, numSamples) {
  # point_grid: data frame with columns $long and $lat, one row per prediction site
  # covariates are:
  # intercept, lat, lon, elevation, lat*elevation, lon*elevation, lu_wetland, lu_pasture
  # Land use is inherited from the nearest training observation.

  n_points <- nrow(point_grid)

  # Pre-compute nearest-neighbour land use for every grid point (independent of
  # MCMC samples, so done once here rather than inside the sample loop).
  nn_idx        <- sapply(1:n_points, function(j) {
    which.min((df$long - point_grid$long[j])^2 + (df$lat - point_grid$lat[j])^2)
  })
  lu_wetland_grid <- as.integer(df$landuse[nn_idx] == "W")
  lu_pasture_grid <- as.integer(df$landuse[nn_idx] == "P")

  expectations  <- matrix(NA, nrow = n_points, ncol = numSamples)
  variances     <- matrix(NA, nrow = n_points, ncol = numSamples)

  for (i in 1:numSamples) {
    print(paste0('Starting Sample ', i))

    sample_idx <- sample(1:length(post$phi), 1)

    phi   <- post$phi[sample_idx]
    theta <- post$theta[sample_idx]
    sigma <- post$sigma[sample_idx]
    beta  <- post$beta[sample_idx, ]

    V        <- computeV(phi, nu, theta)
    V_inv    <- solve(V)
    residual <- X - D %*% beta  # shared across all points for this sample

    # for (j in 1:n_points) {
    #   long_j <- point_grid$long[j]
    #   lat_j  <- point_grid$lat[j]

    #   elevation <- get_elevation(long_j, lat_j)
    #   d_new <- matrix(c(1, lat_j, long_j, elevation,
    #                     lat_j * elevation, long_j * elevation,
    #                     lu_wetland_grid[j], lu_pasture_grid[j]), nrow = 1)

    #   p <- computeMaternCorrFromPoint(phi, nu, long_j, lat_j)

    #   expectations[j, i] <- as.numeric(d_new %*% beta + theta * t(p) %*% V_inv %*% residual)
    #   variances[j, i]    <- as.numeric(sigma * (1 - (theta^2) * t(p) %*% V_inv %*% p))
    # }

    point_results <- mclapply(1:n_points, function(j) {
      long_j <- point_grid$long[j]
      lat_j  <- point_grid$lat[j]

      elevation <- get_elevation(long_j, lat_j)
      d_new <- matrix(c(1, lat_j, long_j, elevation,
                        lat_j * elevation, long_j * elevation,
                        lu_wetland_grid[j], lu_pasture_grid[j]), nrow = 1)

      p <- computeMaternCorrFromPoint(phi, nu, long_j, lat_j)

      expec <- as.numeric(d_new %*% beta + theta * t(p) %*% V_inv %*% residual)
      var   <- as.numeric(sigma * (1 - (theta^2) * t(p) %*% V_inv %*% p))

      list(expec = expec, var = var)
    }, mc.cores = 16)

    expectations[, i] <- sapply(point_results, `[[`, "expec")
    variances[, i]    <- sapply(point_results, `[[`, "var")
  }

  exp_grid <- rowMeans(expectations)
  var_grid <- rowMeans(variances) + apply(expectations, 1, var)

  # Returns a list of named lists, indexed as ret[[j]]$exp / $var / $long / $lat
  lapply(1:n_points, function(j) {
    list(
      exp  = exp_grid[j],
      var  = var_grid[j],
      long = point_grid$long[j],
      lat  = point_grid$lat[j]
    )
  })
}


# ── Prediction grid (MD, DE, NJ, PA) ─────────────────────────────────────────
granularity <- 0.025

point_grid <- expand.grid(
  long = seq(-80.5, -73.9, by = granularity),
  lat  = seq(37.9,  42.3,  by = granularity)
)


pred <- get_model_predictions(point_grid = point_grid, 100)
save(pred, file = "farmland_predictive_surface.RData")