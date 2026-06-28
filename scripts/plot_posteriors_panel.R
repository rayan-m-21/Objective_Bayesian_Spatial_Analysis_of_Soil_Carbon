library(ggplot2)
library(gridExtra)
library(geoR)

# ── Load posterior samples ────────────────────────────────────────────────────
load("posteriors.RData")   # post$phi, post$theta, post$sigma, post$beta

# ── Compute MAP estimates from marginal maximisation ─────────────────────────
df             <- read.csv("data/measured_soil_data_filled.csv")
df$landuse     <- ifelse(df$landuse == "X", "F", df$landuse)
X              <- df$soc
lu_wetland     <- as.integer(df$landuse == "W")
lu_pasture     <- as.integer(df$landuse == "P")
D              <- cbind(1, df$lat, df$long, df$elevation,
                        df$lat * df$elevation, df$long * df$elevation,
                        lu_wetland, lu_pasture)
dist_matrix            <- as.matrix(dist(cbind(df$long, df$lat)))
unique_site_idx        <- !duplicated(df[, c("long", "lat")])
unique_coords          <- df[unique_site_idx, c("long", "lat")]
D_compressed           <- D[unique_site_idx, ]
compressed_dist_matrix <- as.matrix(dist(unique_coords))
n <- nrow(D); k <- ncol(D); m <- nrow(D_compressed)
nu <- 2.0

computeMaternMatrix <- function(phi, nu) {
  R <- matrix(0, n, n)
  pos <- dist_matrix > 0
  r_phi <- dist_matrix[pos] / phi
  term1 <- 2^(1 - nu) / gamma(nu)
  R[pos] <- term1 * (r_phi)^nu * besselK(r_phi, nu)
  diag(R) <- 1
  R[dist_matrix == 0] <- 1
  R
}

copmuteCompressedMaternMatrix <- function(phi, nu) {
  R <- matrix(0, m, m)
  pos <- compressed_dist_matrix > 0
  r_phi <- compressed_dist_matrix[pos] / phi
  term1 <- 2^(1 - nu) / gamma(nu)
  R[pos] <- term1 * (r_phi)^nu * besselK(r_phi, nu)
  diag(R) <- 1
  R
}

computeV <- function(phi, nu, theta) {
  R <- computeMaternMatrix(phi, nu)
  theta * R + (1 - theta) * diag(1, n)
}

computeRefPrior <- function(phi, nu, theta) {
  if (nu < 1) {
    v_of_phi      <- phi^(-2 * nu)
    v_dash_of_phi <- -2 * nu * phi^(-2 * nu - 1)
    v_dash_over_v <- -2 * nu / phi
  } else if (nu == 1) {
    v_of_phi      <- log(phi) / phi^2
    v_dash_of_phi <- -2 * phi^(-3) * log(phi) + phi^(-3)
    v_dash_over_v <- v_dash_of_phi / v_of_phi
  } else {
    v_of_phi      <- phi^(-2)
    v_dash_of_phi <- -2 * phi^(-3)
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
  abs(v_dash_over_v) * sqrt(max(0, sum(diag(M %*% M)) - (1 / (m - k)) * (sum(diag(M)))^2))
}

computeLogPostWithoutBetaSigmasq <- function(phi, nu, theta) {
  V            <- computeV(phi, nu, theta)
  V_inv        <- solve(V)
  log_det_V    <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
  X_proj       <- t(D) %*% V_inv %*% D
  log_det_DtVD <- as.numeric(determinant(X_proj, logarithm = TRUE)$modulus)
  beta_hat     <- solve(X_proj, t(D) %*% V_inv %*% X)
  S_sq         <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))
  ref_prior    <- computeRefPrior(phi, nu, theta)
  if (ref_prior <= 0) return(-1e10)
  -0.5 * log_det_V - 0.5 * log_det_DtVD - ((n - k) / 2) * log(S_sq) + log(ref_prior)
}

h_min <- min(compressed_dist_matrix[compressed_dist_matrix > 0])
h_max <- max(compressed_dist_matrix)

res <- optim(
  par    = c(h_max / 6, 0.5),
  fn     = function(params, nu_val) {
    -computeLogPostWithoutBetaSigmasq(params[1], nu_val, params[2])
  },
  nu_val = nu,
  method = "L-BFGS-B",
  lower  = c(h_min / 3, 0.001),
  upper  = c(2 * h_max / 3, 0.999)
)

phi_hat   <- res$par[1]
theta_hat <- res$par[2]

V        <- computeV(phi_hat, nu, theta_hat)
V_inv    <- solve(V)
X_proj   <- t(D) %*% V_inv %*% D
beta_hat <- solve(X_proj, t(D) %*% V_inv %*% X)
S_sq     <- drop(t(X - D %*% beta_hat) %*% V_inv %*% (X - D %*% beta_hat))
sigma_sq_hat <- S_sq / (n - k + 2)

cat(sprintf("MAP: phi=%.4f  theta=%.4f  sigma^2=%.4f\n", phi_hat, theta_hat, sigma_sq_hat))
cat("MAP beta:", round(beta_hat, 4), "\n")

# ── Helper: single histogram ──────────────────────────────────────────────────
make_hist <- function(samples, map_val, xlab, title, fill_col = "#4e79a7") {
  df_plot <- data.frame(x = samples)
  ggplot(df_plot, aes(x = x)) +
    geom_histogram(aes(y = after_stat(density)),
                   bins = 50, fill = fill_col, colour = "white", linewidth = 0.2) +
    geom_vline(xintercept = map_val, colour = "#e15759", linewidth = 1.0, linetype = "solid") +
    labs(title = title, x = xlab, y = "Density") +
    theme_minimal(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold"),
          axis.title = element_text(size = 8))
}

# ── Build all 11 histograms ───────────────────────────────────────────────────
beta_labels <- c("Intercept", "Lat", "Long", "Elevation",
                 "Lat×Elev", "Lon×Elev", "Wetland", "Pasture")

plots <- list()
plots[["phi"]]   <- make_hist(post$phi,   phi_hat,      "φ",       "Spatial range φ",        "#4e79a7")
plots[["theta"]] <- make_hist(post$theta, theta_hat,    "θ",       "Spatial fraction θ",     "#59a14f")
plots[["sigma"]] <- make_hist(post$sigma, sigma_sq_hat, "σ²", "Marginal variance σ²", "#f28e2b")

for (j in seq_len(8)) {
  key <- paste0("beta", j)
  plots[[key]] <- make_hist(
    post$beta[, j], beta_hat[j],
    xlab  = paste0("β", j),
    title = paste0("β", j, ": ", beta_labels[j]),
    fill_col = "#76b7b2"
  )
}

# ── Save individual plots ─────────────────────────────────────────────────────
dir.create("results/posterior_plots", showWarnings = FALSE, recursive = TRUE)
for (nm in names(plots)) {
  ggsave(sprintf("results/posterior_plots/hist_%s.png", nm),
         plots[[nm]], width = 4, height = 3, dpi = 300)
}

# ── Combined panel (3 rows × 4 cols = 12, last cell empty) ───────────────────
# Order: phi, theta, sigma, beta1-beta8  (11 plots total)
panel <- do.call(grid.arrange, c(plots, list(ncol = 4,
  top = "Posterior distributions with MAP estimate (red line)")))

ggsave("results/posterior_panel.png", panel, width = 16, height = 12, dpi = 300)
cat("Saved: results/posterior_panel.png  +  results/posterior_plots/hist_*.png\n")
