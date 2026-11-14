library(dplyr)
library(tidyr)
library(readr)
library(airportr)

## load csv

weather <- read_csv(
  "weather.csv",
  col_types = cols(.default = col_character())   # avoid type conflicts when stacking
)

## Format data so each airport doesn't have its own column

weather_long <- weather %>%
  rename(Date = 1) %>% # first column has a blank header
  pivot_longer(
    cols = -Date,
    names_to = c("Station", ".value"),
    names_pattern = "^([A-Z]{3})_(.*)$" # e.g. TUS_Min.VisibilityMiles -> TUS, Min.VisibilityMiles
  ) %>%
  mutate(
    Date    = as.Date(Date),  # base R handles "2005-1-1"
    Station = factor(Station),
    PrecipitationIn = if_else(PrecipitationIn == "T", "0.0001", PrecipitationIn) # "T" = trace
  ) %>%
  type_convert()  

weather_long <- weather_long %>% arrange(Station, Date)

weather_long <- weather_long %>% rename(Mean.Dew.PointF = MeanDew.PointF)
weather_long <- weather_long %>% rename(Min.Dew.PointF = Min.DewpointF)

## fill in missing values when appropriate
# this is just an initial trial run of closing small holes
# we need to decide on an approach we want to use for this

weather_long <- weather_long %>%
  mutate(PrecipitationIn = replace_na(PrecipitationIn, 0))

# Count of NAs: one row per Station, one column per variable
na_counts <- weather_long %>%
  group_by(Station) %>%
  summarise(across(-Date, ~ sum(is.na(.x))), .groups = "drop")

na_long <- na_counts %>%
  pivot_longer(-Station, names_to = "Variable", values_to = "n_NA") %>%
  filter(n_NA > 0, Variable != "Events") %>%
  arrange(desc(n_NA))

# function to fill with neighboring days
fill_neighbors <- function(x) {
  idx <- which(is.na(x))
  obs <- which(!is.na(x))
  if (length(idx) == 0 || length(obs) == 0) return(x)
  out <- x
  for (i in idx) {
    prev <- obs[obs < i]
    nxt  <- obs[obs > i]
    p <- if (length(prev)) x[max(prev)] else NA
    n <- if (length(nxt))  x[min(nxt)]  else NA
    out[i] <- mean(c(p, n), na.rm = TRUE)
  }
  out
}

# for now, I only filled in blanks for Station/Variable combos that had 5 or less
# missing values, but we need to figure out what we want to do for all of the 
# missing variables 
# Station/Variable combos with 1-5 NAs (Events is text, so it's excluded)
fill_targets <- na_counts %>%
  pivot_longer(-Station, names_to = "Variable", values_to = "n_NA") %>%
  filter(n_NA > 0, n_NA <= 5, Variable != "Events")

# Make sure rows are in time order within each station
weather_long <- weather_long %>% arrange(Station, Date)

# Fill in only those combos
for (k in seq_len(nrow(fill_targets))) {
  s <- as.character(fill_targets$Station[k])
  v <- fill_targets$Variable[k]
  rows <- weather_long$Station == s
  weather_long[[v]][rows] <- fill_neighbors(weather_long[[v]][rows])
}
rm(s, v, rows, k)

## handle weird temperatures

idx <- which(weather_long$Max.TemperatureF > 150 | weather_long$Max.TemperatureF < -50)
weather_long$Max.TemperatureF[idx] <- NA
weather_long$Max.TemperatureF <- fill_neighbors(weather_long$Max.TemperatureF)

idx <- which(weather_long$Min.TemperatureF > 150 | weather_long$Min.TemperatureF < -50)
weather_long$Min.TemperatureF[idx] <- NA
weather_long$Min.TemperatureF <- fill_neighbors(weather_long$Min.TemperatureF)

idx <- which(weather_long$Mean.TemperatureF > 150 | weather_long$Mean.TemperatureF < -50)
weather_long$Mean.TemperatureF[idx] <- NA
weather_long$Mean.TemperatureF <- fill_neighbors(weather_long$Mean.TemperatureF)

## clean up Events col to be more informative

events <- c("Fog", "Hail", "Rain", "Snow", "Thunderstorm", "Tornado")

for (e in events) {
  weather_long[[e]] <- as.integer(grepl(e, weather_long$Events, fixed = TRUE))
}
# Days with no event: str_detect gives NA when Events is NA, so make those 0
weather_long <- weather_long %>%
  mutate(across(all_of(events), ~ replace_na(.x, 0L)))

weather_long$Events <- NULL
rm(events, e)

## clean up wind direction

weather_long$WindDirDegrees[weather_long$WindDirDegrees == -1] <- NA

## clean up cloud cover

weather_long$CloudCover <- ceiling(weather_long$CloudCover)
weather_long$CloudCover[weather_long$CloudCover < 0 | weather_long$CloudCover > 8] <- NA

## gust and wind
weather_long$Max.Gust.SpeedMPH[weather_long$Max.Gust.SpeedMPH > 999] <- NA
weather_long$Max.Wind.SpeedMPH[weather_long$Max.Wind.SpeedMPH > 999] <- NA

## decisions to make

# what to do with days where min, mean, max temp do not agree?
# what to do with days with really high gusts?
# what to do with days where max gust is lowered than max wind?
# what to do with days where mean wind speed is higher than max wind speed?
# what to do with days where min, mean, max hum do not agree?
# 

