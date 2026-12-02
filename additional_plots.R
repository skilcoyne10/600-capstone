library(dplyr)
library(tidyr)
library(ggplot2)

temp <- wx %>%
  transmute(
    Station = as.character(Station),
    Date = as.Date(Date),
    temp = Mean.TemperatureF
  ) %>%
  arrange(Station, Date)

plot_theme <- theme_minimal(base_size = 14) +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    plot.title = element_text(face = "bold", size = 22, colour = "#183247"),
    plot.subtitle = element_text(colour = "#526574", margin = margin(b = 15)),
    axis.title = element_text(face = "bold", colour = "#183247"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#E5EBEF"),
    plot.margin = margin(18, 24, 16, 18)
  )

# 1. Temporal correlation across airports
max_lag <- 30

temporal <- temp %>%
  group_by(Station) %>%
  group_modify(~ {
    dates <- .x$Date
    values <- .x$temp
    lags <- 0:max_lag
    
    tibble(
      lag = lags,
      rho = vapply(lags, function(h) {
        later <- values[match(dates + h, dates)]
        ok <- is.finite(values) & is.finite(later)
        if (sum(ok) < 3) return(NA_real_)
        suppressWarnings(cor(values[ok], later[ok]))
      }, numeric(1))
    )
  }) %>%
  ungroup() %>%
  filter(is.finite(rho)) %>%
  group_by(lag) %>%
  summarise(
    avg = mean(rho),
    q25 = quantile(rho, 0.25),
    q75 = quantile(rho, 0.75),
    .groups = "drop"
  )

p_temporal <- ggplot(temporal, aes(lag, avg)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), fill = "#B8DEEA", alpha = 0.7) +
  geom_line(colour = "#176B87", linewidth = 1.3) +
  geom_point(
    data = filter(temporal, lag %% 5 == 0),
    colour = "#176B87", size = 2.4
  ) +
  scale_x_continuous(breaks = seq(0, max_lag, by = 5)) +
  labs(
    title = "Temporal correlation of daily mean temperature",
    subtitle = "Line shows the airport average. Shading shows the middle 50% of airports.",
    x = "Gap between observations (days)",
    y = "Pearson correlation"
  ) +
  plot_theme

# 2. Spatial correlation between airport pairs
stations <- intersect(sort(unique(temp$Station)), rownames(D))

wide <- temp %>%
  filter(Station %in% stations) %>%
  pivot_wider(names_from = Station, values_from = temp)

# Use the same airport order in both matrices.
C <- cor(as.matrix(wide[, stations]), use = "pairwise.complete.obs")
dist_km <- D[stations, stations]
upper <- upper.tri(C)

spatial <- tibble(km = dist_km[upper], rho = C[upper]) %>%
  filter(is.finite(km), is.finite(rho))

spatial_avg <- spatial %>%
  group_by(bin = floor(km / 200)) %>%
  summarise(km = mean(km), rho = mean(rho), .groups = "drop")

p_spatial <- ggplot(spatial, aes(km, rho)) +
  geom_point(colour = "#7C8BA1", alpha = 0.28, size = 1.5) +
  geom_line(data = spatial_avg, colour = "#8C3D66", linewidth = 1.3) +
  geom_point(data = spatial_avg, colour = "#8C3D66", size = 2.2) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(
    title = "Spatial correlation of daily mean temperature",
    subtitle = "The curve shows averages in 200 km bins.",
    x = "Distance between airports (km)",
    y = "Pearson correlation"
  ) +
  plot_theme

print(p_temporal)
print(p_spatial)


# Align the distance matrix with the correlation matrix.
C <- cor(as.matrix(R[,stations]), use = "pairwise.complete.obs")
airport_order <- colnames(C)
dist_km <- D[airport_order, airport_order]
pairs <- upper.tri(C)

spatial_resid <- tibble(
  km = dist_km[pairs],
  rho = C[pairs]
) %>%
  filter(is.finite(km), is.finite(rho))

spatial_resid_avg <- spatial_resid %>%
  group_by(bin = floor(km / 200)) %>%
  summarise(km = mean(km), rho = mean(rho), .groups = "drop")

p_spatial_resid <- ggplot(spatial_resid, aes(km, rho)) +
  geom_hline(yintercept = 0, colour = "#A9B6BF", linetype = "dashed") +
  geom_point(colour = "#7C8BA1", alpha = 0.28, size = 1.5) +
  geom_line(data = spatial_resid_avg, colour = "#8C3D66", linewidth = 1.3) +
  geom_point(data = spatial_resid_avg, colour = "#8C3D66", size = 2.2) +
  scale_x_continuous(labels = scales::label_comma()) +
  labs(
    title = "Spatial correlation of temperature anomalies",
    subtitle = "The curve shows averages in 200 km bins.",
    x = "Distance between airports (km)",
    y = "Pearson correlation of seasonal residuals"
  ) +
  plot_theme

print(p_spatial_resid)


region_airports <- list(
  West = "ABQ BFL BZN COS DEN EKO ELP EUG FLG GEG GJT LAS LAX OAK OLM PDX PHX RNO SAN SEA SFO SLC TUS",
  Plains = "AMA AUS BIS CLL DFW DSM FAR FOE FSD HOU LNK MAF MCI MOT OKC OMA RAP SAT SUX TUL",
  Great_Lakes_Ohio_Valley = "BMG CLE CMI CVG DLH DTW FNT GRB GRR IND LAN LCK MKE MSN MSP RFD SDF STL TVC",
  Southeast = "ATL BHM BNA BTR CHA CHS CLT CRW EYW FLL GNV LIT MCO MEM MIA MOB MYR RDU SAV TLH",
  Northeast_Mid_Atlantic = "AIY ALB BOS BUF BWI HFD IAD ILG LGA PHL PIT PVD RIC UNV"
)
region_key <- purrr::imap_dfr(region_airports, function(codes, region) {
  tibble::tibble(
    airport = strsplit(trimws(codes), "\\s+")[[1]],
    region = region
  )
})

region_colors <- c(
  West = "#285EA8",
  Plains = "#B84618",
  Great_Lakes_Ohio_Valley = "#147562",
  Southeast = "#9B4277",
  Northeast_Mid_Atlantic = "#805B14"
)

plot_data <- purrr::imap_dfr(mod$fits, function(airport_fits, station) {
  b <- coef(airport_fits[["Mean.TemperatureF"]])
  tibble::tibble(airport = station, term = names(b), estimate = unname(b))
}) |>
  dplyr::left_join(region_key, by = "airport") |>
  dplyr::mutate(term = factor(term, levels = unique(term))) |>
  dplyr::group_by(term) |>
  dplyr::ungroup()

ggplot(plot_data, aes(term, estimate, colour = region, group = airport)) +
  geom_hline(yintercept = 0,linetype = "dashed") +
  geom_line(linewidth = 0.65, alpha = 0.65) +
  geom_point(size = 1.9, alpha = 0.85) +
  scale_colour_manual(values = region_colors, guide = "none") +
  labs(
    title = "Mean-temperature coefficients by airport",
    x = "Coefficient",
    y = "Fitted estimate"
  ) +
  plot_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


plot_rmse_by_month <- function(sc, pred_col = "pred", title = "") {
  monthly_rmse <- sc %>%
    mutate(
      err = actual - .data[[pred_col]],
      target = factor(
        sub("\\.TemperatureF$", "", v),
        levels = c("Min", "Mean", "Max")
      )
    ) %>%
    group_by(Station, target, mo) %>%
    summarise(rmse = sqrt(mean(err^2, na.rm = TRUE)), .groups = "drop")
  
  ggplot(monthly_rmse, aes(mo, rmse, colour = target, group = target)) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 1.8) +
    facet_wrap(vars(Station), ncol = 3) +
    scale_x_continuous(
      breaks = 1:12, labels = month.abb, limits = c(0.7, 12.3),
      expand = expansion(mult = 0)
    ) +
    scale_colour_manual(
      values = c(Min = "#3264A8", Mean = "#08786E", Max = "#B84A25"),
      labels = c("Minimum", "Mean", "Maximum")
    ) +
    labs(title = title, x = NULL, y = "RMSE (°F)", colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 23, face = "bold", colour = "#183247",
        margin = margin(b = 14)
      ),
      plot.title.position = "plot",
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(16, 20, 12, 18),
      strip.background = element_rect(fill = "#EEF3F6", colour = NA),
      strip.text = element_text(
        face = "bold", colour = "#183247", margin = margin(5, 0, 5, 0)
      ),
      panel.spacing = grid::unit(1.15, "lines"),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#E4EBF0", linewidth = 0.4),
      axis.title.y = element_text(face = "bold", margin = margin(r = 9)),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      legend.position = "bottom",
      legend.text = element_text(size = 11)
    )
}

plot_rmse_by_month(
  sc, "pred",
  "Monthly RMSE (2014), days 16–20"
)

