library(geoR)
library(parallel)

set.seed(2024)

# ── Load full dataset ──────────────────────────────────────────────────────────
df_full         <- read.csv("data/measured_soil_data_filled.csv")
df_full$landuse <- ifelse(df_full$landuse == "X", "F", df_full$landuse)
df_full         <- df_full[complete.cases(df_full[, c("soc","lat","long","elevation","landuse")]), ]

# ── Assign unique sites to 10 folds ───────────────────────────────────────────
sites        <- unique(df_full[, c("long", "lat")])
sites$fold   <- sample(rep(1:10, length.out = nrow(sites)))
dir.create("results/cv_results", showWarnings = FALSE, recursive = TRUE)
save(sites, file = "results/cv_results/fold_assignments.RData")

cat(sprintf("Dataset: %d observations, %d unique sites\n", nrow(df_full), nrow(sites)))
cat("Sites per fold:\n"); print(table(sites$fold))


# ── Model functions (identical to fit_bayesian.R, read globals each call) ─────

computeMaternMatrix <- function(phi, nu) {
  R   <- matrix(0, n, n)
  pos <- dist_matrix > 0
  r_phi <- dist_matrix[pos] / phi
  term1 <- 2^(1 - nu) / gamma(nu)
  R[pos] <- term1 * (r_phi)^nu * besselK(r_phi, nu)
  diag(R) <- 1
  R[dist_matrix == 0] <- 1
  return(R)
}

copmuteCompressedMaternMatrix <- function(phi, nu) {
  R   <- matrix(0, m, m)
  pos <- compressed_dist_matrix > 0
  r_phi <- compressed_dist_matrix[pos] / phi
  term1 <- 2^(1 - nu) / gamma(nu)
  R[pos] <- term1 * (r_phi)^nu * besselK(r_phi, nu)
  diag(R) <- 1
  return(R)
}

computeV <- function(phi, nu, theta) {
  R <- computeMaternMatrix(phi, nu)
  return(theta * R + (1 - theta) * diag(1, n))
}

computeRefPrior <- function(phi, nu, theta) {
  if (nu < 1) {
    v_of_phi      <- phi ^ (-2 * nu)
    v_dash_of_phi <- -2 * nu * phi ^ (-2 * nu - 1)
    v_dash_over_v <- -2 * nu / phi
  } else if (nu == 1) {
    v_of_phi      <- log(phi) / phi^2
    v_dash_of_phi <- -2 * (phi^(-3)) * log(phi) + phi^(-3)
    v_dash_over_v <- v_dash_of_phi / v_of_phi
  } else {
    v_of_phi      <- phi^(-2)
    v_dash_of_phi <- -2 * (phi^(-3))
    v_dash_over_v <- -2 / phi
  }

  R     <- copmuteCompressedMaternMatrix(phi, nu)
  B_phi <- (R - matrix(1, m, m)) / v_of_phi
  B_inv <- tryCatch(solve(B_phi), error = function(e) NULL)
  if (is.null(B_inv)) return(0)

  P_phi <- tryCatch({
    inner <- t(D_compressed) %*% B_inv %*% D_compressed
    diag(1, m) - D_compressed %*% solve(inner) %*% t(D_compressed) %*% B_inv
  }, error = function(e) NULL)
  if (is.null(P_phi)) return(0)

  r_phi  <- compressed_dist_matrix / phi
  R_dash <- (1 / phi) * (2^(1 - nu) / gamma(nu)) * (r_phi)^(nu + 1) * besselK(r_phi, nu - 1)
  diag(R_dash) <- 0

  Q_phi     <- (R_dash / v_dash_of_phi) - B_phi
  M         <- Q_phi %*% B_inv %*% P_phi
  prior_val <- abs(v_dash_over_v) * sqrt(max(0, sum(diag(M %*% M)) - (1 / (m - k)) * (sum(diag(M)))^2))
  return(prior_val)
}

computeLogPostWithoutBetaSigmasq <- function(phi, nu, theta) {
  V             <- computeV(phi, nu, theta)
  V_inv         <- solve(V)
  log_det_V     <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
  X_proj        <- t(D) %*% V_inv %*% D
  log_det_DtVD  <- as.numeric(determinant(X_proj, logarithm = TRUE)$modulus)
  beta_hat      <- solve(X_proj, t(D) %*% V_inv %*% X)
  S_sq          <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))
  ref_prior     <- computeRefPrior(phi, nu, theta)
  if (ref_prior <= 0) return(-Inf)
  return(-0.5 * log_det_V - 0.5 * log_det_DtVD - ((n - k) / 2) * log(S_sq) + log(ref_prior))
}

computeLogAcceptProb <- function(phi_old, phi_new, theta_old, theta_new, nu) {
  log_new <- computeLogPostWithoutBetaSigmasq(phi_new, nu, theta_new)
  if (!is.finite(log_new)) return(-Inf)   # always reject proposals into degenerate region
  log_old <- computeLogPostWithoutBetaSigmasq(phi_old, nu, theta_old)
  posterior_comp <- log_new - log_old
  jump_comp      <- log(theta_new * (1 - theta_new) * phi_new) -
                    log(theta_old * phi_old * (1 - theta_old))
  return(posterior_comp + jump_comp)
}

run_sample_chain <- function(n_iter, n_burn, prop_sd_theta, prop_sd_phi, nu) {
  num_accepted <- 0
  trace_phi    <- numeric(n_iter)
  trace_theta  <- numeric(n_iter)
  trace_sigma  <- numeric(n_iter)
  trace_beta   <- matrix(0, nrow = n_iter, ncol = k)

  trace_phi[1]    <- 0.5 * max(dist_matrix)
  trace_theta[1]  <- 0.5
  trace_sigma[1]  <- var(X)
  trace_beta[1, ] <- solve(t(D) %*% D, t(D) %*% X)

  for (s in 2:n_iter) {
    theta_curr <- trace_theta[s - 1]
    phi_curr   <- trace_phi[s - 1]

    phi_prop   <- exp(log(phi_curr)   + rnorm(1, sd = prop_sd_phi))
    theta_prop <- 1 / (1 + exp(-log(theta_curr / (1 - theta_curr)) - rnorm(1, sd = prop_sd_theta)))

    alpha        <- exp(min(0, computeLogAcceptProb(phi_curr, phi_prop, theta_curr, theta_prop, nu)))
    accepted     <- runif(1) < alpha

    trace_phi[s]   <- if (accepted) phi_prop   else phi_curr
    trace_theta[s] <- if (accepted) theta_prop else theta_curr
    if (accepted) num_accepted <- num_accepted + 1

    if (accepted) {
      V           <- computeV(phi_prop, nu, theta_prop)
      V_inv       <- solve(V)
      X_proj      <- t(D) %*% V_inv %*% D
      X_proj_inv  <- solve(X_proj)
      beta_hat    <- X_proj_inv %*% t(D) %*% V_inv %*% X
      S_sq        <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))
      shape       <- (n - k) / 2
      rate        <- S_sq / 2
      trace_sigma[s]  <- 1 / rgamma(1, shape = shape, rate = rate)
      beta_covar      <- trace_sigma[s] * X_proj_inv
      trace_beta[s, ] <- beta_hat + t(chol(beta_covar)) %*% rnorm(k)
    } else {
      trace_sigma[s]  <- trace_sigma[s - 1]
      trace_beta[s, ] <- trace_beta[s - 1, ]
    }
  }

  cat(sprintf("    Acceptance rate: %.3f\n", num_accepted / n_iter))
  keep <- (n_burn + 1):n_iter
  list(phi   = trace_phi[keep],
       theta = trace_theta[keep],
       sigma = trace_sigma[keep],
       beta  = trace_beta[keep, , drop = FALSE])
}


# ── 10-fold cross-validation ───────────────────────────────────────────────────
nu            <- 2.0
n_iter        <- 4000
n_burn        <- 1000
prop_sd_theta <- 0.5
prop_sd_phi   <- 0.5

for (fold in 1:10) {
  out_file <- sprintf("results/cv_results/cv_fold_%02d.RData", fold)

  if (file.exists(out_file)) {
    cat(sprintf("\nFold %02d — already exists, skipping.\n", fold))
    next
  }

  cat(sprintf("\n=== Fold %02d / 10  [%s] ===\n", fold, format(Sys.time(), "%H:%M:%S")))

  # ── Identify test sites and split observations ───────────────────────────
  test_sites   <- sites[sites$fold == fold, c("long", "lat")]
  site_key     <- paste(df_full$long, df_full$lat)
  test_key     <- paste(test_sites$long, test_sites$lat)
  is_test      <- site_key %in% test_key
  df_train     <- df_full[!is_test, ]
  df_test      <- df_full[is_test, ]

  cat(sprintf("  Train: %d obs (%d sites)  |  Test: %d obs (%d sites)\n",
              nrow(df_train), nrow(unique(df_train[, c("long","lat")])),
              nrow(df_test),  nrow(test_sites)))

  # ── Rebuild all globals for the training subset ──────────────────────────
  lu_wetland             <- as.integer(df_train$landuse == "W")
  lu_pasture             <- as.integer(df_train$landuse == "P")
  X                      <- df_train$soc
  D                      <- cbind(1, df_train$lat, df_train$long, df_train$elevation,
                                  df_train$lat * df_train$elevation,
                                  df_train$long * df_train$elevation,
                                  lu_wetland, lu_pasture)
  dist_matrix            <- as.matrix(dist(cbind(df_train$long, df_train$lat)))
  unique_site_idx        <- !duplicated(df_train[, c("long", "lat")])
  unique_coords          <- df_train[unique_site_idx, c("long", "lat")]
  D_compressed           <- D[unique_site_idx, ]
  compressed_dist_matrix <- as.matrix(dist(unique_coords))
  n                      <- nrow(D)
  k                      <- ncol(D)
  m                      <- nrow(D_compressed)

  # ── Run chain ────────────────────────────────────────────────────────────
  t_start <- proc.time()

  post <- tryCatch(
    run_sample_chain(n_iter, n_burn, prop_sd_theta, prop_sd_phi, nu),
    error = function(e) {
      cat(sprintf("  ERROR: %s\n", conditionMessage(e)))
      NULL
    }
  )

  elapsed_min <- (proc.time() - t_start)[["elapsed"]] / 60
  cat(sprintf("  Elapsed: %.1f min\n", elapsed_min))

  if (!is.null(post)) {
    save(post, df_test, df_train, fold, file = out_file)
    cat(sprintf("  Saved → %s\n", out_file))
  }
}

cat(sprintf("\nAll folds complete. %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
