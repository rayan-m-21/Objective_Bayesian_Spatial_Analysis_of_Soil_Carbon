library(ggplot2)
library(maps)

load("nearest_predictive_surface.RData")  # loads: pred

df <- read.csv("data/measured_soil_data_filled.csv")
df$landuse <- ifelse(df$landuse == "X", "F", df$landuse)

# ── Flatten pred list to data frame ───────────────────────────────────────────
pred_df <- data.frame(
  long = sapply(pred, `[[`, "long"),
  lat  = sapply(pred, `[[`, "lat"),
  exp  = sapply(pred, `[[`, "exp"),
  var  = sapply(pred, `[[`, "var")
)
pred_df$sd <- sqrt(pmax(pred_df$var, 0))

# ── Determine scale limits from in-state values only ──────────────────────────
target_states <- c("maryland", "delaware", "new jersey", "pennsylvania")
region        <- maps::map.where("state", pred_df$long, pred_df$lat)
in_states     <- !is.na(region) & sub(":.*", "", region) %in% target_states
pred_masked   <- pred_df[in_states, ]

mean_limits <- range(pred_masked$exp)
sd_limits   <- range(pred_masked$sd)

# ── State outlines ────────────────────────────────────────────────────────────
state_borders <- map_data("state", region = target_states)

# ── White mask: bounding box with state-shaped holes ─────────────────────────
# Draw the full raster, then cover everything outside with white.
# ggplot2's geom_polygon punches holes when subgroup differs within a group.
bb <- data.frame(
  long = c(-81.5, -72.5, -72.5, -81.5),
  lat  = c(37.0,  37.0,  43.5,  43.5)
)
mask_outer <- data.frame(long = bb$long, lat = bb$lat,
                         group = "mask", subgroup = 1L)

state_groups <- sort(unique(state_borders$group))
state_holes  <- lapply(seq_along(state_groups), function(k) {
  sg <- state_borders[state_borders$group == state_groups[k], ]
  data.frame(long = sg$long, lat = sg$lat,
             group = "mask", subgroup = as.integer(k + 1L))
})
mask_df <- do.call(rbind, c(list(mask_outer), state_holes))

# ── Shared theme ──────────────────────────────────────────────────────────────
map_theme <- theme_minimal() +
  theme(
    axis.title       = element_blank(),
    panel.grid       = element_line(colour = "grey90", linewidth = 0.3),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA),
    legend.position  = "right"
  )

land_use_labels <- c("F" = "Forest", "W" = "Wetland", "P" = "Pasture")

# ── Plot 1: Predictive mean ───────────────────────────────────────────────────
p_mean <- ggplot(pred_df, aes(x = long, y = lat, fill = exp)) +
  geom_raster(interpolate = TRUE) +
  scale_fill_viridis_c(option = "plasma", name = "SOC\n(mean)",
                       limits = mean_limits, na.value = "white") +
  geom_polygon(data = mask_df,
               aes(x = long, y = lat, group = group, subgroup = subgroup),
               fill = "white", colour = NA, inherit.aes = FALSE) +
  geom_polygon(data = state_borders,
               aes(x = long, y = lat, group = group),
               fill = NA, colour = "grey40", linewidth = 0.5,
               inherit.aes = FALSE) +
  geom_point(data = df,
             aes(x = long, y = lat, shape = landuse),
             colour = "white", size = 1.2, alpha = 0.7, inherit.aes = FALSE) +
  scale_shape_manual(values = c("F" = 16, "W" = 15, "P" = 17),
                     labels = land_use_labels, name = "Land use") +
  guides(shape = guide_legend(override.aes = list(colour = "grey20", size = 2))) +
  coord_fixed(ratio = 1.2,
              xlim = c(-81.5, -72.5), ylim = c(37.0, 43.5)) +
  ggtitle("Predictive mean SOC") +
  map_theme

# ── Plot 2: Predictive SD ─────────────────────────────────────────────────────
p_sd <- ggplot(pred_df, aes(x = long, y = lat, fill = sd)) +
  geom_raster(interpolate = TRUE) +
  scale_fill_viridis_c(option = "mako", name = "SOC\n(SD)",
                       limits = sd_limits, direction = -1,
                       na.value = "white") +
  geom_polygon(data = mask_df,
               aes(x = long, y = lat, group = group, subgroup = subgroup),
               fill = "white", colour = NA, inherit.aes = FALSE) +
  geom_polygon(data = state_borders,
               aes(x = long, y = lat, group = group),
               fill = NA, colour = "grey40", linewidth = 0.5,
               inherit.aes = FALSE) +
  geom_point(data = df,
             aes(x = long, y = lat, shape = landuse),
             colour = "white", size = 1.0, alpha = 0.5, inherit.aes = FALSE) +
  scale_shape_manual(values = c("F" = 16, "W" = 15, "P" = 17),
                     labels = land_use_labels, name = "Land use") +
  guides(shape = guide_legend(override.aes = list(colour = "grey20", size = 2))) +
  coord_fixed(ratio = 1.2,
              xlim = c(-81.5, -72.5), ylim = c(37.0, 43.5)) +
  ggtitle("Predictive uncertainty (SD)") +
  map_theme

# ── Save ──────────────────────────────────────────────────────────────────────
ggsave("results/plot_pred_mean.png", p_mean, width = 9, height = 7, dpi = 150)
ggsave("results/plot_pred_sd.png",   p_sd,   width = 9, height = 7, dpi = 150)

cat("Saved: results/plot_pred_mean.png, results/plot_pred_sd.png\n")

cat(sprintf("\nPredictive mean  — range: [%.2f, %.2f],  median: %.2f\n",
            mean_limits[1], mean_limits[2], median(pred_masked$exp)))
cat(sprintf("Predictive SD    — range: [%.2f, %.2f],  median: %.2f\n",
            sd_limits[1],   sd_limits[2],   median(pred_masked$sd)))
