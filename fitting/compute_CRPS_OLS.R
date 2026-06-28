library(ggplot2)
library(maps)
library(gridExtra)

# ── Fold 06 excluded for the same reason as compute_CRPS.R ───────────────────
fold_files <- sort(list.files("results/cv_results", pattern = "cv_fold_[0-9]+\\.RData",
                               full.names = TRUE))
fold_files <- fold_files[!grepl("fold_06", fold_files)]

# ── Closed-form CRPS for N(mu, sigma^2) ──────────────────────────────────────
# Gneiting & Raftery (2007): CRPS = sigma*[z*(2Phi(z)-1) + 2*phi(z) - 1/sqrt(pi)]
# where z = (y - mu) / sigma
crps_normal <- function(y, mu, sigma) {
  z <- (y - mu) / sigma
  sigma * (z * (2 * pnorm(z) - 1) + 2 * dnorm(z) - 1 / sqrt(pi))
}

# ── OLS CV ────────────────────────────────────────────────────────────────────
compute_fold_ols <- function(fold_file) {
  e <- new.env()
  load(fold_file, envir = e)
  df_test  <- e$df_test
  df_train <- e$df_train
  fold_id  <- e$fold

  X_tr <- df_train$soc
  D_tr <- cbind(1, df_train$lat, df_train$long, df_train$elevation,
                df_train$lat  * df_train$elevation,
                df_train$long * df_train$elevation,
                as.integer(df_train$landuse == "W"),
                as.integer(df_train$landuse == "P"))
  D_te <- cbind(1, df_test$lat, df_test$long, df_test$elevation,
                df_test$lat  * df_test$elevation,
                df_test$long * df_test$elevation,
                as.integer(df_test$landuse == "W"),
                as.integer(df_test$landuse == "P"))

  n_tr <- nrow(D_tr); k <- ncol(D_tr); n_te <- nrow(D_te)

  DtD_inv  <- solve(t(D_tr) %*% D_tr)
  beta_hat <- DtD_inv %*% t(D_tr) %*% X_tr
  sigma2   <- sum((X_tr - D_tr %*% beta_hat)^2) / (n_tr - k)

  mu_te <- as.numeric(D_te %*% beta_hat)

  # Predictive variance: sigma^2 * (1 + d_*'(D'D)^{-1}d_*)
  # accounts for both noise and uncertainty in beta_hat
  lev    <- rowSums((D_te %*% DtD_inv) * D_te)   # vectorised leverage
  pv_te  <- sigma2 * (1 + lev)

  crps_vals <- crps_normal(df_test$soc, mu_te, sqrt(pv_te))

  cat(sprintf("Fold %02d OLS: CRPS mean=%.4f  sd=%.4f  RMSE=%.4f\n",
              fold_id,
              mean(crps_vals),
              sd(crps_vals),
              sqrt(mean((df_test$soc - mu_te)^2))))

  data.frame(
    fold     = fold_id,
    long     = df_test$long,
    lat      = df_test$lat,
    soc_obs  = df_test$soc,
    landuse  = df_test$landuse,
    mu_pred  = mu_te,
    pred_sd  = sqrt(pv_te),
    crps     = crps_vals,
    stringsAsFactors = FALSE
  )
}

cat("=== OLS cross-validation ===\n")
ols_list   <- lapply(fold_files, compute_fold_ols)
ols_df     <- do.call(rbind, ols_list)
rownames(ols_df) <- NULL
write.csv(ols_df, "results/crps_ols_scores.csv", row.names = FALSE)
cat("Saved: results/crps_ols_scores.csv\n")

# ── Load Bayesian results ─────────────────────────────────────────────────────
if (!file.exists("results/crps_scores.csv"))
  stop("results/crps_scores.csv not found — run compute_CRPS.R first.")
bayes_df <- read.csv("results/crps_scores.csv", stringsAsFactors = FALSE)

# ── Merge on shared key ───────────────────────────────────────────────────────
ols_df$key   <- paste(ols_df$fold,   round(ols_df$long,   6),
                      round(ols_df$lat,    6), round(ols_df$soc_obs, 6))
bayes_df$key <- paste(bayes_df$fold, round(bayes_df$long, 6),
                      round(bayes_df$lat,  6), round(bayes_df$soc_obs, 6))

comb <- merge(
  ols_df[,   c("key","fold","long","lat","soc_obs","landuse",
               "mu_pred","pred_sd","crps")],
  bayes_df[, c("key","crps")],
  by = "key", suffixes = c("_ols","_bayes")
)
comb <- comb[!is.na(comb$crps_ols) & !is.na(comb$crps_bayes), ]
cat(sprintf("\nMatched %d observations across %d folds.\n",
            nrow(comb), length(unique(comb$fold))))

# ── Per-fold summaries ────────────────────────────────────────────────────────
fold_summ <- do.call(rbind, lapply(split(comb, comb$fold), function(fd) {
  data.frame(
    fold       = fd$fold[1],
    n          = nrow(fd),
    mean_ols   = mean(fd$crps_ols),
    sd_ols     = sd(fd$crps_ols),
    mean_bayes = mean(fd$crps_bayes),
    sd_bayes   = sd(fd$crps_bayes),
    rmse_ols   = sqrt(mean((fd$soc_obs - fd$mu_pred)^2))
  )
}))
rownames(fold_summ) <- NULL
write.csv(fold_summ, "results/crps_comparison_folds.csv", row.names = FALSE)

# ── Overall summary table ─────────────────────────────────────────────────────
n_folds <- nrow(fold_summ)
summ_tbl <- data.frame(
  metric  = c("Mean CRPS (all obs)", "SD CRPS (all obs)",
              "Mean of fold means", "SD of fold means",
              "SE of fold means", "RMSE (OLS, all obs)"),
  OLS     = c(mean(comb$crps_ols),   sd(comb$crps_ols),
              mean(fold_summ$mean_ols),  sd(fold_summ$mean_ols),
              sd(fold_summ$mean_ols)  / sqrt(n_folds),
              sqrt(mean((comb$soc_obs - comb$mu_pred)^2))),
  Bayesian = c(mean(comb$crps_bayes), sd(comb$crps_bayes),
               mean(fold_summ$mean_bayes), sd(fold_summ$mean_bayes),
               sd(fold_summ$mean_bayes) / sqrt(n_folds),
               NA)
)
cat("\n=== Model comparison ===\n")
print(summ_tbl, digits = 4, row.names = FALSE)
write.csv(summ_tbl, "results/crps_comparison_summary.csv", row.names = FALSE)

# ── Shared map theme ──────────────────────────────────────────────────────────
target_states <- c("maryland", "delaware", "new jersey", "pennsylvania")
state_borders <- map_data("state", region = target_states)

map_theme <- theme_minimal() +
  theme(axis.title       = element_blank(),
        panel.grid       = element_line(colour = "grey90", linewidth = 0.3),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        legend.position  = "right",
        plot.title       = element_text(size = 11, face = "bold"))

add_borders <- function(p)
  p + geom_polygon(data = state_borders,
                   aes(x = long, y = lat, group = group),
                   fill = NA, colour = "grey40", linewidth = 0.5,
                   inherit.aes = FALSE) +
    coord_fixed(ratio = 1.2, xlim = c(-81.5, -72.5), ylim = c(37.0, 43.5))

# ── Plot 1: Per-fold grouped bar chart ────────────────────────────────────────
bar_df <- rbind(
  data.frame(fold = fold_summ$fold, mean_crps = fold_summ$mean_ols,   model = "OLS"),
  data.frame(fold = fold_summ$fold, mean_crps = fold_summ$mean_bayes, model = "Bayesian spatial")
)
bar_df$fold <- factor(bar_df$fold)

p_bar <- ggplot(bar_df, aes(x = fold, y = mean_crps, fill = model)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_fill_manual(values = c("OLS" = "#4e79a7", "Bayesian spatial" = "#e15759"),
                    name = NULL) +
  labs(title = "Mean CRPS per fold", x = "Fold", y = "Mean CRPS") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top",
        plot.title = element_text(face = "bold"))

# ── Plot 2: CRPS distribution (violin + jitter) ───────────────────────────────
viol_df <- rbind(
  data.frame(crps = comb$crps_ols,   model = "OLS"),
  data.frame(crps = comb$crps_bayes, model = "Bayesian spatial")
)

p_violin <- ggplot(viol_df, aes(x = model, y = crps, fill = model)) +
  geom_violin(alpha = 0.6, trim = TRUE) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  scale_fill_manual(values = c("OLS" = "#4e79a7", "Bayesian spatial" = "#e15759"),
                    guide = "none") +
  labs(title = "CRPS distribution across all test observations",
       x = NULL, y = "CRPS") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

# ── Plot 3: Scatter OLS CRPS vs Bayesian CRPS ────────────────────────────────
lim <- range(c(comb$crps_ols, comb$crps_bayes))
p_scatter <- ggplot(comb, aes(x = crps_ols, y = crps_bayes)) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  annotate("text", x = lim[2] * 0.7, y = lim[1] + diff(lim) * 0.05,
           label = "y = x  (OLS = Bayesian)", colour = "red", size = 3) +
  labs(title = "CRPS per observation: OLS vs Bayesian spatial",
       x = "OLS CRPS", y = "Bayesian spatial CRPS") +
  coord_equal(xlim = lim, ylim = lim) +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

# ── Plot 4: CRPS difference map (Bayesian − OLS; negative = Bayesian wins) ───
comb$crps_diff <- comb$crps_bayes - comb$crps_ols
dlim <- max(abs(quantile(comb$crps_diff, c(0.02, 0.98))))

p_diff <- add_borders(
  ggplot(comb, aes(x = long, y = lat, colour = crps_diff)) +
    geom_point(size = 2.5, alpha = 0.85) +
    scale_colour_gradient2(
      low = "#2166ac", mid = "white", high = "#d6604d",
      midpoint = 0, limits = c(-dlim, dlim),
      name = "CRPS diff\n(Bayes − OLS)"
    ) +
    ggtitle("CRPS difference (Bayesian − OLS)\nBlue = Bayesian better, Red = OLS better") +
    map_theme
)

# ── Plot 5: Side-by-side OLS CRPS map and Bayesian CRPS map ──────────────────
shared_lim <- quantile(c(comb$crps_ols, comb$crps_bayes), c(0.02, 0.98))

p_map_ols <- add_borders(
  ggplot(comb, aes(x = long, y = lat, colour = crps_ols)) +
    geom_point(size = 2.3, alpha = 0.85) +
    scale_colour_viridis_c(option = "inferno", direction = -1,
                           limits = shared_lim, oob = scales::squish,
                           name = "CRPS") +
    ggtitle("OLS predictive CRPS") +
    map_theme
)

p_map_bayes <- add_borders(
  ggplot(comb, aes(x = long, y = lat, colour = crps_bayes)) +
    geom_point(size = 2.3, alpha = 0.85) +
    scale_colour_viridis_c(option = "inferno", direction = -1,
                           limits = shared_lim, oob = scales::squish,
                           name = "CRPS") +
    ggtitle("Bayesian spatial CRPS") +
    map_theme
)

# ── Plot 6: OLS predicted vs observed ────────────────────────────────────────
p_predobs <- ggplot(comb, aes(x = soc_obs, y = mu_pred)) +
  geom_point(alpha = 0.5, size = 1.5) +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  labs(title = "OLS: predicted vs observed SOC",
       x = "Observed SOC", y = "OLS predicted SOC") +
  theme_minimal(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

# ── Save all plots ────────────────────────────────────────────────────────────
ggsave("results/compare_crps_by_fold.png",    p_bar,     width = 8,  height = 5,  dpi = 300)
ggsave("results/compare_crps_violin.png",     p_violin,  width = 6,  height = 5,  dpi = 300)
ggsave("results/compare_crps_scatter.png",    p_scatter, width = 5,  height = 5,  dpi = 300)
ggsave("results/compare_crps_diff_map.png",   p_diff,    width = 9,  height = 7,  dpi = 300)
ggsave("results/compare_ols_predicted_obs.png", p_predobs, width = 5, height = 5, dpi = 300)

side_panel <- grid.arrange(p_map_ols, p_map_bayes, ncol = 2)
ggsave("results/compare_crps_maps_side_by_side.png", side_panel,
       width = 16, height = 7, dpi = 300)

cat("\nSaved plots:\n")
cat("  compare_crps_by_fold.png\n")
cat("  compare_crps_violin.png\n")
cat("  compare_crps_scatter.png\n")
cat("  compare_crps_diff_map.png\n")
cat("  compare_crps_maps_side_by_side.png\n")
cat("  compare_ols_predicted_obs.png\n")
cat(sprintf("\nDone. %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
