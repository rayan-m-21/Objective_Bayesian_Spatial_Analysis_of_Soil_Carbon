library(geoR)
library(parallel)

df             <- read.csv("data/measured_soil_data_filled.csv")
df$landuse     <- ifelse(df$landuse == "X", "F", df$landuse)
X              <- df$soc
lu_wetland     <- as.integer(df$landuse == "W")  # baseline = Forest
lu_pasture     <- as.integer(df$landuse == "P")
D              <- cbind(1, df$lat, df$long, df$elevation,
                        df$lat * df$elevation, df$long * df$elevation,
                        lu_wetland, lu_pasture)
dist_matrix <- as.matrix(dist(cbind(df$long, df$lat)))

# Compute the compressed version of D (with unique locations)
unique_site_idx <- !duplicated(df[, c("long", "lat")])
unique_coords          <- df[unique_site_idx, c("long", "lat")]
D_compressed           <- D[unique_site_idx, ]
compressed_dist_matrix <- as.matrix(dist(unique_coords))

n <- nrow(D)
k <- ncol(D)
m <- nrow(D_compressed)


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

copmuteCompressedMaternMatrix <- function(phi, nu) {
  R <- matrix(0, m, m)

  pos <- compressed_dist_matrix > 0
  r_phi <- compressed_dist_matrix[pos] / phi

  term1 <- 2^(1 - nu) / gamma(nu)
  term2 <- (r_phi)^nu
  term3 <- besselK(r_phi, nu)

  R[pos] <- term1 * term2 * term3
  diag(R) <- 1
  return(R)
}

computeV <- function(phi, nu, theta) {
  R <- computeMaternMatrix(phi, nu)
  return(theta * R + (1 - theta) * diag(1, n))
}

computeRefPrior <- function(phi, nu, theta) {
  if (nu < 1) {
    v_of_phi <- phi ^ (-2 * nu)
    v_dash_of_phi <- -2 * nu * phi ^ (-2 * nu - 1)
    v_dash_over_v <- -2 * nu / phi
  } else if (nu == 1) {
    v_of_phi <- log(phi) / phi^2
    v_dash_of_phi <- -2 * (phi ^(-3)) * log(phi) + phi^(-3)
    v_dash_over_v <- v_dash_of_phi / v_of_phi
  } else {
    v_of_phi <- phi^(-2)
    v_dash_of_phi <- -2 * (phi ^ (-3))
    v_dash_over_v <- -2 / phi
  }

  R <- copmuteCompressedMaternMatrix(phi, nu)

  # compute stable B matrix
  B_phi <- (R - matrix(1, m, m)) / v_of_phi
  B_inv <- tryCatch({
          solve(B_phi)
        }, error = function(e) {
          return(NULL)
        })

  # If B_phi was non-invertible, exit early with a 0 prior density
  if (is.null(B_inv)) return(0)


  P_phi <- tryCatch({
    inner_matrix <- t(D_compressed) %*% B_inv %*% D_compressed
    diag(1, m) - D_compressed %*% solve(inner_matrix) %*% t(D_compressed) %*% B_inv
  }, error = function(e) {
    return(NULL)
  })

  if (is.null(P_phi)) return(0)

  r_phi <- compressed_dist_matrix / phi
  R_dash <- (1 / phi) * (2^(1 - nu) / gamma(nu)) * (r_phi)^(nu + 1) * besselK(r_phi, nu - 1)
  diag(R_dash) <- 0

  Q_phi <- (R_dash / v_dash_of_phi) - B_phi
  M <- Q_phi %*% B_inv %*% P_phi

  prior_val <- abs(v_dash_over_v) * sqrt(max(0, sum(diag(M %*% M)) - (1 / (m - k)) * (sum(diag(M)))^2))

  return(prior_val)
}

computeLogPostWithoutBetaSigmasq <- function(phi, nu, theta) {
  V <- computeV(phi, nu, theta)
  V_inv <- solve(V)
  log_det_V <- as.numeric(determinant(V, logarithm = TRUE)$modulus)

  X_proj <- t(D) %*% V_inv %*% D
  log_det_DtVD <- as.numeric(determinant(X_proj, logarithm = TRUE)$modulus)

  beta_hat <- beta_hat <- solve(X_proj, t(D) %*% V_inv %*% X)
  S_sq <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))

  ref_prior <- computeRefPrior(phi, nu, theta)
  if (ref_prior <= 0) return(-1e10)

  log_post <- -0.5 * log_det_V - 0.5 * log_det_DtVD - ((n - k) / 2) * log(S_sq) + log(ref_prior)

  return(log_post)
}

nu <- 2.0

h_min <- min(compressed_dist_matrix[compressed_dist_matrix > 0])
h_max <- max(compressed_dist_matrix)

lower_bounds <- c(h_min / 3, 0.001)
upper_bounds <- c(2 * h_max / 3, 0.999)
start_vals   <- c(h_max / 6, 0.5)

obj_fun <- function(params, nu_val) {
    phi_val   <- params[1]
    theta_val <- params[2]

    log_val <- computeLogPostWithoutBetaSigmasq(phi_val, nu_val, theta_val)

    return(-log_val)
}

res <- optim(
      par     = start_vals,
      fn      = obj_fun,
      nu_val  = nu,
      method  = "L-BFGS-B",
      lower   = lower_bounds,
      upper   = upper_bounds
    )

phi_hat <- res$par[1]
theta_hat <- res$par[2]

print('Phi_hat')
print(phi_hat)
print('Theta_hat')
print(theta_hat)


# Compute S^2 for sigma_sq_har
V <- computeV(phi_hat, nu, theta_hat)
V_inv <- solve(V)
X_proj <- t(D) %*% V_inv %*% D
beta_hat <- beta_hat <- solve(X_proj, t(D) %*% V_inv %*% X)
S_sq <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))
sigma_sq_hat = S_sq / (n - k + 2)

print('Sigma_sq hat')
print(sigma_sq_hat)

# Compute Beta_hat
beta_hat <- solve(X_proj, t(D) %*% V_inv %*% X)

print('Beta hat')
print(beta_hat)