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

computeLogAcceptProb <- function(phi_old, phi_new, theta_old, theta_new, nu) {
  posterior_comp <- computeLogPostWithoutBetaSigmasq(phi_new, nu, theta_new) - computeLogPostWithoutBetaSigmasq(phi_old, nu, theta_old)
  jump_comp <- log(theta_new * (1 - theta_new) * phi_new) - log(theta_old * phi_old * (1 - theta_old))
  return(posterior_comp + jump_comp)
}

run_sample_chain <- function(n_iter, n_burn, prop_sd_theta, prop_sd_phi, nu) {
  num_accepted <- 0

  # Storage matrices
  trace_phi   <- numeric(n_iter)
  trace_theta <- numeric(n_iter)
  trace_sigma <- numeric(n_iter)
  trace_beta  <- matrix(0, nrow = n_iter, ncol = k)

  # Initial Values
  trace_phi[1] <- 0.5 * max(dist_matrix)
  trace_theta[1] <- 0.5
  trace_sigma[1] <- var(X)
  trace_beta[1, ] <- solve(t(D) %*% D, t(D) %*% X)  # OLS regression param

  for (t in 2:n_iter) {
    theta_curr <- trace_theta[t - 1]
    phi_curr <- trace_phi[t - 1]

    # propose new values
    phi_prop <- exp(log(phi_curr) + rnorm(1, mean=0,sd=prop_sd_phi))
    theta_prop <- 1 / (1 + exp(-log(theta_curr / (1 - theta_curr)) - rnorm(1, mean=0,sd=prop_sd_theta)))

    # accept prop
    alpha <- exp(min(0, computeLogAcceptProb(phi_curr, phi_prop, theta_curr, theta_prop, nu)))

    accepted_flag <- FALSE
    if (runif(1) < alpha) {
      # Accept
      accepted_flag <- TRUE
      trace_phi[t] <- phi_prop
      trace_theta[t] <- theta_prop
      num_accepted <- num_accepted + 1
    } else {
      accepted_flag <- FALSE
      trace_phi[t] <- phi_curr
      trace_theta[t] <- theta_curr
    }

    if (accepted_flag) {
      # Compute values needed for resampling
      V <- computeV(phi_prop, nu, theta_prop)
      V_inv <- solve(V)
      X_proj <- t(D) %*% V_inv %*% D
      X_proj_inv <- solve(X_proj)
      beta_hat <- X_proj_inv %*% t(D) %*% V_inv %*% X
      S_sq <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))

      # Resample Sigma_sq
      shape <- (n - k) / 2
      rate <- S_sq / 2
      trace_sigma[t] <- 1 / rgamma(1, shape=shape, rate=rate)

      # Resample Beta (mean is Beta_har, var is sigma^2 * X_proj_inv)
      beta_covar <- trace_sigma[t] * X_proj_inv
      trace_beta[t, ] <- beta_hat + t(chol(beta_covar)) %*% rnorm(k)
    } else {
      # Reuse values
      trace_sigma[t] <- trace_sigma[t - 1]
      trace_beta[t, ] <- trace_beta[t - 1, ]
    }
  }

  print(num_accepted / n_iter)

  keep <- (n_burn + 1):n_iter

  posteriors <- list(
    phi   = trace_phi[keep],
    theta = trace_theta[keep],
    sigma = trace_sigma[keep],
    beta  = trace_beta[keep, , drop = FALSE]
  )

  return(posteriors)
}

find_optimum_smoothness <- function() {
  nu_grid <- seq(0.1, 2.0, by = 0.1)

  h_min <- min(compressed_dist_matrix[compressed_dist_matrix > 0])
  h_max <- max(compressed_dist_matrix)

  lower_bounds <- c(h_min / 3, 0.001)
  upper_bounds <- c(2 * h_max / 3, 0.999)
  start_vals   <- c(h_max / 6, 0.5)

  # Target function for optim (needs to return MINUS log-likelihood for minimization)
  obj_fun <- function(params, nu_val) {
    phi_val   <- params[1]
    theta_val <- params[2]

    log_val <- computeLogPostWithoutBetaSigmasq(phi_val, nu_val, theta_val)

    return(-log_val)
  }

  results <- mclapply(nu_grid, function(current_nu) {
    opt_res <- optim(
      par     = start_vals,
      fn      = obj_fun,
      nu_val  = current_nu,
      method  = "L-BFGS-B",
      lower   = lower_bounds,
      upper   = upper_bounds
    )
    -opt_res$value
  }, mc.cores = 18)

  best_log_liks <- unlist(results)

  # Select the plug-in nu that maximizes the profile surface
  hat_nu <- nu_grid[which.max(best_log_liks)]
  print(paste("Optimized Smoothness Plug-in value:", hat_nu))

  png("results/profile_nu.png", width = 700, height = 450)
  plot(nu_grid, best_log_liks, type = "b", pch = 19, col = "steelblue",
       xlab = expression(nu), ylab = "Profile log-likelihood",
       main = "Profile log-likelihood vs Matern smoothness parameter")
  abline(v = hat_nu, col = "firebrick", lty = 2, lwd = 1.5)
  legend("topright", legend = paste("optimal nu =", hat_nu),
         col = "firebrick", lty = 2, lwd = 1.5, bty = "n")
  dev.off()

  return(hat_nu)
}

find_optimum_smoothness() # got v = 2.0

post <- run_sample_chain(4000, 1000, 0.5, 0.5, 2.0)
save(post, file = "posteriors.RData")