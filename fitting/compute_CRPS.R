library(parallel)
library(ggplot2)
library(maps)

nu <- 2.0

# Fold 06 excluded: the sole pasture site falls in it, making the training set
# rank-deficient (pasture column all-zero → D'V⁻¹D singular).
fold_files <- sort(list.files("results/cv_results", pattern = "cv_fold_[0-9]+\\.RData",
                               full.names = TRUE))
fold_files <- fold_files[!grepl("fold_06", fold_files)]
cat(sprintf("Processing %d folds: %s\n", length(fold_files),
            paste(sub(".*fold_", "", sub("\\.RData", "", fold_files)), collapse = ", ")))

# ── CRPS helper ───────────────────────────────────────────────────────────────
# Efficient O(S log S) energy-score formula:
#   CRPS = (1/S) Σ|y - y^(i)| - (1/2S²) Σ_i Σ_j |y^(i) - y^(j)|
# The double sum is evaluated via the sorted-sample identity:
#   Σ_i Σ_j |y_i - y_j| = 2 Σ_i y_(i) (2i - 1 - S)  [y_(i) sorted ascending]
crps_score <- function(y_obs, y_samp) {
  S    <- length(y_samp)
  t1   <- mean(abs(y_obs - y_samp))
  ys   <- sort(y_samp)
  t2   <- sum(ys * (2L * seq_len(S) - 1L - S)) / S^2
  t1 - t2
}

# ── Matérn correlation from one new point to all training points ──────────────
matern_corr_point <- function(phi, long_j, lat_j, long_tr, lat_tr) {
  d   <- sqrt((long_tr - long_j)^2 + (lat_tr - lat_j)^2)
  p   <- numeric(length(d))
  pos <- d > 0
  if (any(pos)) {
    r   <- d[pos] / phi
    c1  <- 2^(1 - nu) / gamma(nu)
    p[pos] <- c1 * r^nu * besselK(r, nu)
  }
  p[!pos] <- 1
  p
}

# ── Per-fold CRPS computation ─────────────────────────────────────────────────
compute_fold_crps <- function(fold_file) {
  e <- new.env()
  load(fold_file, envir = e)
  post     <- e$post
  df_test  <- e$df_test
  df_train <- e$df_train
  fold_id  <- e$fold

  cat(sprintf("\n=== Fold %02d  [train=%d  test=%d] [%s] ===\n",
              fold_id, nrow(df_train), nrow(df_test),
              format(Sys.time(), "%H:%M:%S")))

  # Training structures
  X_tr   <- df_train$soc
  D_tr   <- cbind(1, df_train$lat, df_train$long, df_train$elevation,
                  df_train$lat  * df_train$elevation,
                  df_train$long * df_train$elevation,
                  as.integer(df_train$landuse == "W"),
                  as.integer(df_train$landuse == "P"))
  dist_tr <- as.matrix(dist(cbind(df_train$long, df_train$lat)))
  n_tr    <- nrow(D_tr)

  # Test design matrix (uses each observation's actual covariates)
  D_te  <- cbind(1, df_test$lat, df_test$long, df_test$elevation,
                 df_test$lat  * df_test$elevation,
                 df_test$long * df_test$elevation,
                 as.integer(df_test$landuse == "W"),
                 as.integer(df_test$landuse == "P"))
  n_te  <- nrow(df_test)

  make_V <- function(phi, theta) {
    R <- matrix(0, n_tr, n_tr)
    pos <- dist_tr > 0
    r   <- dist_tr[pos] / phi
    c1  <- 2^(1 - nu) / gamma(nu)
    R[pos] <- c1 * r^nu * besselK(r, nu)
    diag(R) <- 1
    R[dist_tr == 0] <- 1
    theta * R + (1 - theta) * diag(1, n_tr)
  }

  S <- length(post$phi)   # 3000 post-burn-in samples

  # Parallelise over posterior samples; for each sample draw one y* per test point
  preds <- mclapply(seq_len(S), function(i) {
    phi   <- post$phi[i];   theta <- post$theta[i]
    sigma <- post$sigma[i]; beta  <- post$beta[i, ]

    V_inv <- tryCatch(solve(make_V(phi, theta)), error = function(e) NULL)
    if (is.null(V_inv)) return(rep(NA_real_, n_te))

    resid <- X_tr - D_tr %*% beta

    sapply(seq_len(n_te), function(j) {
      p_j      <- matern_corr_point(phi, df_test$long[j], df_test$lat[j],
                                    df_train$long, df_train$lat)
      mu_star  <- as.numeric(D_te[j, ] %*% beta +
                               theta * crossprod(p_j, V_inv %*% resid))
      var_star <- as.numeric(sigma *
                               (1 - theta^2 * crossprod(p_j, V_inv %*% p_j)))
      rnorm(1, mu_star, sqrt(max(0, var_star)))
    })
  }, mc.cores = 16)

  # n_te × S matrix of predictive draws
  y_mat <- do.call(cbind, preds)

  crps_vals <- sapply(seq_len(n_te), function(j) {
    ys <- y_mat[j, !is.na(y_mat[j, ])]
    if (length(ys) < 100) {
      warning(sprintf("Fold %02d point %d: only %d valid samples", fold_id, j, length(ys)))
      return(NA_real_)
    }
    crps_score(df_test$soc[j], ys)
  })

  cat(sprintf("  CRPS  mean=%.4f  sd=%.4f  (n=%d valid)\n",
              mean(crps_vals, na.rm = TRUE),
              sd(crps_vals,   na.rm = TRUE),
              sum(!is.na(crps_vals))))

  data.frame(
    fold    = fold_id,
    long    = df_test$long,
    lat     = df_test$lat,
    soc_obs = df_test$soc,
    landuse = df_test$landuse,
    crps    = crps_vals,
    stringsAsFactors = FALSE
  )
}

# ── Run all folds ─────────────────────────────────────────────────────────────
all_results <- lapply(fold_files, compute_fold_crps)
results_df  <- do.call(rbind, all_results)
rownames(results_df) <- NULL

write.csv(results_df, "results/crps_scores.csv", row.names = FALSE)
cat("\nSaved: results/crps_scores.csv\n")

# ── Per-fold summary ──────────────────────────────────────────────────────────
fold_summary <- do.call(rbind, lapply(split(results_df, results_df$fold), function(fd) {
  data.frame(fold      = fd$fold[1],
             n         = sum(!is.na(fd$crps)),
             mean_crps = mean(fd$crps, na.rm = TRUE),
             sd_crps   =   sd(fd$crps, na.rm = TRUE))
}))
rownames(fold_summary) <- NULL

cat("\n=== Per-fold CRPS ===\n")
print(fold_summary, digits = 4, row.names = FALSE)
write.csv(fold_summary, "results/crps_fold_summary.csv", row.names = FALSE)

# ── Overall summary ───────────────────────────────────────────────────────────
valid  <- results_df$crps[!is.na(results_df$crps)]
fmeans <- fold_summary$mean_crps
n_folds <- length(fmeans)

cat("\n=== Overall CRPS ===\n")
cat(sprintf("  Mean CRPS (all obs):        %.4f\n", mean(valid)))
cat(sprintf("  SD   CRPS (all obs):        %.4f\n", sd(valid)))
cat(sprintf("  Mean of fold means:         %.4f\n", mean(fmeans)))
cat(sprintf("  SD   of fold means:         %.4f\n", sd(fmeans)))
cat(sprintf("  SE   of fold means (n=%d):  %.4f\n", n_folds,
            sd(fmeans) / sqrt(n_folds)))

# ── Map of CRPS scores ────────────────────────────────────────────────────────
target_states <- c("maryland", "delaware", "new jersey", "pennsylvania")
state_borders <- map_data("state", region = target_states)

plot_df  <- results_df[!is.na(results_df$crps), ]
crps_lim <- quantile(plot_df$crps, c(0.02, 0.98))

p_map <- ggplot(plot_df, aes(x = long, y = lat, colour = crps)) +
  geom_point(size = 2.8, alpha = 0.85) +
  scale_colour_viridis_c(
    option = "inferno", direction = -1,
    limits = crps_lim, oob = scales::squish,
    name   = "CRPS"
  ) +
  geom_polygon(data = state_borders,
               aes(x = long, y = lat, group = group),
               fill = NA, colour = "grey40", linewidth = 0.5,
               inherit.aes = FALSE) +
  coord_fixed(ratio  = 1.2,
              xlim   = c(-81.5, -72.5),
              ylim   = c(37.0,  43.5)) +
  ggtitle("Leave-one-site-out CRPS") +
  theme_minimal() +
  theme(axis.title       = element_blank(),
        panel.grid       = element_line(colour = "grey90", linewidth = 0.3),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        legend.position  = "right")

ggsave("results/crps_map.png", p_map, width = 9, height = 7, dpi = 300)
cat("Saved: results/crps_map.png\n")

cat(sprintf("\nDone. %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
