library(dplyr)
library(tidyr)
library(ggplot2)
library(corrplot)
library(sf)

# Run Model1 and Model2 scripts before running this script. 
# This creates most of the plots used in the presentation. 
# It is separated out from the model-building code to make it a little less dense.
# Many of these plots exist in the model-building scripts, just in more
# investigative forms

## correlation plot
nice_names <- c(
  Mean.TemperatureF         = "Temperature",
  Mean.Dew.PointF           = "Dew Point",
  Mean.Humidity             = "Humidity",
  Mean.Sea.Level.PressureIn = "Sea-level Pressure",
  Mean.VisibilityMiles      = "Visibility",
  Mean.Wind.SpeedMPH        = "Wind Speed",
  PrecipitationIn           = "Precipitation",
  WindDirDegrees            = "Wind Direction"
)

cor_nice <- weather_cor
dimnames(cor_nice) <- list(nice_names[rownames(cor_nice)], nice_names[colnames(cor_nice)])

p_corr <- corrplot(cor_nice,
                   method = "color", type = "lower", diag = FALSE,
                   order = "hclust",                       # puts related variables next to each other
                   col = COL2("RdBu", 200),                # red = negative, blue = positive
                   addCoef.col = "grey15", number.cex = 0.75, number.digits = 2,
                   addgrid.col = "white",
                   tl.col = "black", tl.srt = 45, tl.cex = 0.85, cl.cex = 0.75,
                   mar = c(0, 0, 2, 0)) + 
  theme(text = element_text(face = "bold"))


## 1. Temporal correlation across airports (slide 4)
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
p_temporal

##  Spatial correlation between airport pairs (slide 4)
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

## detroit seasonal fit

dtw_all <- wx %>%
  filter(Station == "DTW") %>%
  arrange(Date) %>%
  mutate(seasonal = as.numeric(cbind(1, season_basis(Date, 6)) %*% coef(fitted1)),
         period   = ifelse(year(Date) == 2014, "2014 (validation)", "2005-2013 (training)"))

start_2014 <- as.Date("2014-01-01")
end_2014   <- max(dtw_all$Date) + 1

p_dtw_season <- ggplot(dtw_all, aes(Date)) +
  annotate("rect", xmin = start_2014, xmax = end_2014, ymin = -Inf, ymax = Inf,
           fill = "steelblue", alpha = 0.08) +
  geom_vline(xintercept = start_2014, linetype = "dashed", color = "grey40") +
  annotate("text", x = start_2014 + 182, y = Inf, label = "2014\nvalidation",
           vjust = 1.3, fontface = "bold", size = 3.5, color = "steelblue4") +
  geom_point(aes(y = Mean.TemperatureF, color = period), size = 0.6, alpha = 0.4) +
  geom_line(data = filter(dtw_all, Date <  start_2014), aes(y = seasonal),
            color = "firebrick", linewidth = 1) +
  geom_line(data = filter(dtw_all, Date >= start_2014), aes(y = seasonal),
            color = "firebrick", linewidth = 1, linetype = "22") +
  scale_color_manual(values = c("2005-2013 (training)" = "grey30",
                                "2014 (validation)"    = "steelblue"), name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = 0.01)) +
  scale_y_continuous(labels = function(x) paste0(x, "°")) +
  labs(x = NULL, y = "Mean temperature (°F)",
       title = "Detroit (DTW): Daily Mean Temperature and Fitted Seasonal Curve",
       subtitle = "Curve fit on 2005-2013 (solid) and extended into 2014 (dashed)") +
  theme_minimal(base_size = 17) +
  theme(plot.title       = element_text(face = "bold"),
        axis.text        = element_text(face = "bold"),
        axis.title       = element_text(face = "bold"),
        legend.text      = element_text(face = "bold"),
        legend.position  = "bottom",
        panel.grid.minor = element_blank())

p_dtw_season
ggsave("figures/dtw_seasonal_fit.png", p_dtw_season, width = 13, height = 5.6, dpi = 300, bg = "white")


## acf and pacf for detroit

plot_cf <- function(r, type = c("ACF", "PACF"), lag.max = 40, base_size = 15) {
  type <- match.arg(type)
  r    <- na.omit(as.numeric(r))
  n    <- length(r)
  ci   <- qnorm(0.975) / sqrt(n)                     # 95% white-noise band
  
  cf <- if (type == "ACF") acf(r, lag.max = lag.max, plot = FALSE)
  else              pacf(r, lag.max = lag.max, plot = FALSE)
  
  df <- tibble(lag = as.numeric(cf$lag), value = as.numeric(cf$acf)) %>%
    filter(lag > 0) %>%                              # drop lag 0 (always 1 for the ACF)
    mutate(sig = abs(value) > ci)
  
  ggplot(df, aes(lag, value)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -ci, ymax = ci,
             fill = "steelblue", alpha = 0.12) +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_hline(yintercept = c(-ci, ci), linetype = "dashed", color = "steelblue", linewidth = 0.5) +
    geom_segment(aes(xend = lag, yend = 0, color = sig), linewidth = 1.1) +
    geom_point(aes(color = sig), size = 1.8) +
    scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey55"),
                       labels = c(`TRUE` = "Outside 95% band", `FALSE` = "Within band"),
                       name = NULL) +
    scale_x_continuous(breaks = seq(0, lag.max, 5), expand = expansion(add = 0.8)) +
    labs(x = "Lag (days)", y = type) +
    theme_minimal(base_size = base_size) +
    theme(plot.title       = element_text(face = "bold"),
          axis.text        = element_text(face = "bold"),
          axis.title       = element_text(face = "bold"),
          legend.text      = element_text(face = "bold"),
          legend.position  = "bottom",
          panel.grid.minor = element_blank())
}

p_acf_dtw  <- plot_cf(resid1, "ACF", base_size=16)
p_pacf_dtw <- plot_cf(resid1, "PACF", base_size=16)

p_acf_dtw
p_pacf_dtw

ggsave("figures/acf_dtw.png",  p_acf_dtw,  width = 7.5, height = 8, dpi = 300, bg = "white")
ggsave("figures/pacf_dtw.png", p_pacf_dtw, width = 7.5, height = 8, dpi = 300, bg = "white")

## nearest neighbors of test airports

states <- st_as_sf(maps::map("state", plot = FALSE, fill = TRUE))

test_sf <- coords %>%
  left_join(summary_df, by = c("Station" = "airport")) %>%
  filter(Station %in% test_airports) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

p_nbr_map <- ggplot() +
  geom_sf(data = states, fill = "grey96", color = "grey70", linewidth = 0.2) +
  geom_sf(data = test_sf, aes(fill = airports_within_500km),
          shape = 21, size = 6, color = "black", stroke = 0.8) +
  ggrepel::geom_text_repel(data = test_sf,
                           aes(label = Station, geometry = geometry),
                           stat = "sf_coordinates", size = 4.5, fontface = "bold",
                           min.segment.length = 0, box.padding = 0.6, seed = 600) +
  scale_fill_distiller(palette = "RdYlGn", direction = 1,
                       limits = c(0, max(test_sf$airports_within_500km)),
                       breaks = scales::breaks_pretty(),
                       name = "Airports\nwithin 500 km") +
  coord_sf(crs = st_crs(5070)) +
  theme_void(base_size = 17) +
  theme(legend.title = element_text(face = "bold"),
        legend.text  = element_text(face = "bold"),
        legend.key.height = unit(1.5, "lines"))

p_nbr_map
ggsave("figures/test_airport_neighbors.png", p_nbr_map, width = 11, height = 7, dpi = 300, bg = "white")

## detroit arma fit

station <- "DTW"
fit_det_mean <- fits[[station]][["Mean.TemperatureF"]]

# Full 2005-2014 DTW series; apply the 2005-2013 model to all of it (no re-estimation)
dtw_full <- full_series(filter(wx, Station == station), "Mean.TemperatureF")
fit_det_all <- Arima(dtw_full$Mean.TemperatureF, model = fit_det_mean,
                     xreg = season_basis(dtw_full$Date, 6))

dtw_full <- dtw_full %>%
  mutate(fitted = as.numeric(fitted(fit_det_all)),
         period = ifelse(year(Date) == 2014, "2014 (validation)", "2005-2013 (training)"))

start_2014 <- as.Date("2014-01-01")
end_2014   <- max(dtw_full$Date) + 1

p_dtw_arma <- ggplot(dtw_full, aes(Date)) +
  annotate("rect", xmin = start_2014, xmax = end_2014, ymin = -Inf, ymax = Inf,
           fill = "steelblue", alpha = 0.08) +
  geom_vline(xintercept = start_2014, linetype = "dashed", color = "grey40", linewidth = 0.8) +
  geom_point(aes(y = Mean.TemperatureF, color = period), size = 0.6, alpha = 0.4) +
  geom_line(data = filter(dtw_full, Date <  start_2014), aes(y = fitted),
            color = "firebrick", linewidth = 0.35) +
  geom_line(data = filter(dtw_full, Date >= start_2014), aes(y = fitted),
            color = "firebrick", linewidth = 0.35, linetype = "22") +
  scale_color_manual(values = c("2005-2013 (training)" = "grey30",
                                "2014 (validation)"    = "steelblue"), name = NULL) +
  guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = 0.01)) +
  scale_y_continuous(labels = function(x) paste0(x, "°")) +
  labs(x = NULL, y = "Mean temperature (°F)",
       title = "Detroit (DTW): Daily Mean Temperature and Seasonal + ARMA(3,1) Fit",
       subtitle = "One-day-ahead fit on 2005-2013 (solid) and out-of-sample in 2014 (dashed)") +
  theme_minimal(base_size = 17) +
  theme(plot.title       = element_text(face = "bold", size = rel(1.15)),
        plot.subtitle    = element_text(size = rel(0.9)),
        axis.text        = element_text(face = "bold"),
        axis.title       = element_text(face = "bold"),
        legend.text      = element_text(face = "bold"),
        legend.position  = "bottom",
        panel.grid.minor = element_blank())

p_dtw_arma
ggsave("figures/dtw_arma_fit.png", p_dtw_arma, width = 13, height = 4, dpi = 300, bg = "white")


## plot seasonal coefficients by region (slide 12)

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

## plot c1 and s1 by region
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

# ---- Regions and colors ----
region_colors <- c(
  West                    = "#285EA8",
  Plains                  = "#B84618",
  Great_Lakes_Ohio_Valley = "#147562",
  Southeast               = "#9B4277",
  Northeast_Mid_Atlantic  = "#805B14"
)

region_labels <- c(
  West                    = "West",
  Plains                  = "Plains",
  Great_Lakes_Ohio_Valley = "Great Lakes / Ohio Valley",
  Southeast               = "Southeast",
  Northeast_Mid_Atlantic  = "Northeast / Mid-Atlantic"
)
# wrapped versions for the side strips, so long names don't eat the plot width
region_strip <- setNames(str_wrap(region_labels, 12), names(region_labels))

region_map <- c(LAX = "West", SFO = "West", SEA = "West", SLC = "West", ABQ = "West",
                DEN = "Plains", DFW = "Plains",
                DLH = "Great_Lakes_Ohio_Valley", DTW = "Great_Lakes_Ohio_Valley",
                LAN = "Great_Lakes_Ohio_Valley", TVC = "Great_Lakes_Ohio_Valley",
                ATL = "Southeast", EYW = "Southeast",
                BOS = "Northeast_Mid_Atlantic", IAD = "Northeast_Mid_Atlantic")

tv0 <- "Mean.TemperatureF"

missing_region <- setdiff(test_airports, names(region_map))
if (length(missing_region)) stop("No region for: ", paste(missing_region, collapse = ", "))

# ---- c1 and s1, with standard errors, for each test airport ----
get_cs <- function(st) {
  f  <- mod$fits[[st]][[tv0]]
  b  <- coef(f)[c("c1", "s1")]
  se <- sqrt(diag(vcov(f)))[c("c1", "s1")]
  tibble(Station = st, coef = c("c1", "s1"), value = unname(b), se = unname(se))
}

cs_df <- bind_rows(lapply(test_airports, get_cs)) %>%
  mutate(Region = factor(region_map[Station], levels = names(region_colors)),
         coef   = factor(coef, levels = c("c1", "s1")),
         lo     = value - 2 * se,
         hi     = value + 2 * se)

# order airports: by region, then by their c1 value within the region (top to bottom)
station_order <- cs_df %>%
  filter(coef == "c1") %>%
  arrange(Region, desc(value)) %>%
  pull(Station)
cs_df$Station <- factor(cs_df$Station, levels = rev(station_order))

# region mean, drawn as a dashed line inside each region's panel
region_means <- cs_df %>%
  group_by(Region, coef) %>%
  summarise(mean_value = mean(value), .groups = "drop")

# ---- Plot ----
p_cs_region <- ggplot(cs_df, aes(value, Station, color = Region)) +
  geom_vline(xintercept = 0, color = "grey50") +
  geom_vline(data = region_means, aes(xintercept = mean_value, color = Region),
             linetype = "dashed", linewidth = 0.6, show.legend = FALSE) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.9, linewidth = 1.3) +
  scale_color_manual(values = region_colors, guide = "none") +
  facet_grid(Region ~ coef, scales = "free", space = "free_y", switch = "y",
             labeller = labeller(Region = region_strip)) +
  labs(x = "Coefficient (°F), ± 2 SE", y = NULL) +
  theme_minimal(base_size = 22) +
  theme(axis.text          = element_text(face = "bold"),
        axis.title         = element_text(face = "bold"),
        strip.text.x       = element_text(face = "bold", hjust = 0),
        strip.text.y.left  = element_text(face = "bold", angle = 0, hjust = 1),
        strip.placement    = "outside",
        panel.border       = element_rect(color = "grey85", fill = NA),
        panel.spacing.x    = unit(2, "lines"),
        panel.spacing.y    = unit(0.4, "lines"))

p_cs_region
ggsave("figures/c1_s1_by_region.png", p_cs_region,
       width = 13, height = 2 + 0.6 * length(test_airports), dpi = 300, bg = "white")

# ARMA Coefficients Plot (slide 14)

arma_tab <- bind_rows(lapply(test_airports, function(st) bind_rows(lapply(targets, function(tv) {
  f  <- mod$fits[[st]][[tv]]
  se <- sqrt(diag(f$var.coef))
  tibble(Station = st, target = tv, term = names(coef(f)), est = coef(f), se = se, z = est / se)
}))))

arma_tab %>% select(Station, target, term, est) %>%
  pivot_wider(names_from = term, values_from = est) %>% print(n = Inf, width = Inf)

region_tab <- tibble::tribble(
  ~Station, ~region,
  "SEA", "West", "SFO", "West", "LAX", "West",
  "SLC", "West", "DEN", "West", "ABQ", "West",
  "DFW", "Plains",
  "DLH", "Great Lakes", "DTW", "Great Lakes",
  "LAN", "Great Lakes", "TVC", "Great Lakes",
  "ATL", "Southeast", "EYW", "Southeast",
  "BOS", "Northeast", "IAD", "Northeast"
)

region_cols <- c("West"                      = "#2F5DA8",   # blue
                 "Plains"                    = "#D2622A",   # orange
                 "Great Lakes" = "#2E8B6E",   # green
                 "Southeast"                 = "#9B3B7A",   # purple
                 "Northeast"  = "#8B6914")   # brown

arma_only <- arma_tab %>%
  filter(target == "Mean.TemperatureF", term %in% c("ar1", "ar2", "ar3", "ma1")) %>%
  mutate(Station = factor(Station, levels = stn_order))

png("arma_coefs.png", width = 1600, height = 800, res = 120)

p_arma <- ggplot(arma_only, aes(est, Station)) +
  geom_vline(xintercept = 0, color = "grey60", linetype = "dashed") +
  geom_pointrange(aes(xmin = est - 2*se, xmax = est + 2*se), color = "steelblue") +
  facet_wrap(~ term, nrow = 1, scales = "free_x") +
  labs(x = "Coefficient (±2 SE)", y = NULL, title = "ARMA(3,1) Coefficients by Airport") +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))

# Nearest Neighbors DTW (slide 17)

library(ggplot2); library(dplyr); library(tibble)
library(ggrepel)   # install.packages(c("ggrepel", "maps")) if needed

us <- map_data("state")

png("dtw_neighbors.png", width = 900, height = 800, res = 120)

plot_df <- tibble(Station = colnames(W), weight = W[st0, ]) %>%
  left_join(coords, by = "Station") %>%
  filter(weight > 0)                      # drop zero-weight stations

ggplot() +
  # US map underlay
  geom_polygon(data = us, aes(long, lat, group = group),
               fill = "grey95", color = "grey70", linewidth = 0.2) +
  # stations: size AND color both encode weight
  geom_point(data = arrange(plot_df, weight),   # draws big weights on top
             aes(lon, lat, size = weight, color = weight), alpha = 0.8) +
  # non-overlapping labels for the heavier stations only
  geom_label_repel(data = filter(plot_df, weight > 0.02),
                   aes(lon, lat, label = Station),
                   size = 3.5, fontface = "bold",
                   fill = alpha("white", 0.8), label.size = 0,
                   box.padding = 0.5, point.padding = 0.3,
                   min.segment.length = 0, max.overlaps = Inf,
                   seed = 1) +
  scale_color_viridis_c(option = "plasma", direction = -1, name = "Weight") +
  scale_size_continuous(range = c(2, 10), guide = "none") +
  coord_quickmap() +
  labs(title = "DTW Nearest Neighbor Weights",
       subtitle = "Weighted by Haversine Distances", x = NULL, y = NULL) +
  theme_minimal()

ggsave()

## plot rmse by month (slide 18)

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

## rmse by month - detroit only

plot_rmse_month_stn <- function(sc, st = "DTW", pred_col = "pred", base_size = 17) {
  sc %>%
    filter(Station == st) %>%
    mutate(err    = actual - .data[[pred_col]],
           target = factor(sub(".TemperatureF", "", v), levels = c("Max", "Min", "Mean"))) %>%
    group_by(target, mo) %>%
    summarise(rmse = sqrt(mean(err^2, na.rm = TRUE)), .groups = "drop") %>%
    ggplot(aes(mo, rmse, color = target)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    scale_x_continuous(breaks = 1:12, labels = month.abb) +
    scale_y_continuous(labels = function(x) paste0(x, "°")) +
    scale_color_brewer(palette = "Set1") +
    expand_limits(y = 0) +
    labs(x = NULL, y = "RMSE (°F)") +
    scale_colour_manual(
      values = c(Min = "#3264A8", Mean = "#08786E", Max = "#B84A25")) +
    theme_minimal(base_size = base_size) +
    theme(axis.text        = element_text(face = "bold"),
          axis.title       = element_text(face = "bold"),
          legend.text      = element_text(face = "bold"),
          legend.position  = "bottom",
          panel.grid.minor = element_blank())
}

p_dtw_month <- plot_rmse_month_stn(sc, "DTW")
p_dtw_month
ggsave("figures/dtw_rmse_by_month.png", p_dtw_month, width = 8, height = 7, dpi = 300, bg = "white")

## dtw days 16-20 rmse

st0 <- "DTW"; tv0 <- "Mean.TemperatureF"

dtw_val <- sc %>%
  filter(Station == st0, v == tv0) %>%
  mutate(x = mo + (h - 3) * 0.15) %>%                  # spread days 16-20 across each month slot
  select(mo, h, x, Observed = actual, `Full model` = pred, `Seasonal + ARMA` = armax) %>%
  pivot_longer(c(Observed, `Full model`, `Seasonal + ARMA`),
               names_to = "series", values_to = "temp") %>%
  mutate(series = factor(series, levels = c("Observed", "Seasonal + ARMA", "Full model")))

p_dtw_1620 <- ggplot(dtw_val, aes(x, temp, color = series, group = interaction(series, mo))) +
  annotate("rect", xmin = 1:12 - 0.38, xmax = 1:12 + 0.38, ymin = -Inf, ymax = Inf,
           fill = "grey92", alpha = 0.7) +                       # one band per month
  geom_line(aes(linetype = series), linewidth = 1) +
  geom_point(aes(shape = series), size = 2.6) +
  scale_color_manual(values = c("Observed"        = "steelblue",
                                "Seasonal + ARMA" = "gray50",
                                "Full model"      = "firebrick"), name = NULL) +
  scale_linetype_manual(values = c("Observed" = "solid", "Seasonal + ARMA" = "22",
                                   "Full model" = "solid"), name = NULL) +
  scale_shape_manual(values = c("Observed" = 16, "Seasonal + ARMA" = 17, "Full model" = 15),
                     name = NULL) +
  scale_x_continuous(breaks = 1:12, labels = month.abb, expand = expansion(add = 0.2)) +
  scale_y_continuous(labels = function(x) paste0(x, "°")) +
  labs(x = "Days 16-20 of each month, 2014", y = "Mean temperature (°F)") +
  theme_minimal(base_size = 17) +
  theme(axis.text          = element_text(face = "bold"),
        axis.title         = element_text(face = "bold"),
        legend.text        = element_text(face = "bold"),
        legend.position    = "bottom",
        legend.key.width   = unit(2.5, "lines"),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank())

p_dtw_1620
ggsave("figures/dtw_2014_days16to20.png", p_dtw_1620, width = 13, height = 5.6, dpi = 300, bg = "white")

