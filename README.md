# STATS 600 Capstone: Short-Range Airport Temperature Forecasting

Forecast daily **max, mean, and min temperature** at 15 U.S. airports, **1 to 5 days ahead**. Each month we're given days 1–15 and predict days 16–20. That makes 3 targets × 15 airports × 12 months × 5 days = **2,700 predictions** per validation year. The scoring metric is MSE.

**Test airports:** ABQ, ATL, BOS, DEN, DFW, DLH, DTW, EYW, IAD, LAN, LAX, SEA, SFO, SLC, TVC

**Data:** daily weather at 98 airports, January 1, 2005 through December 31, 2014 (`weather.rda`)

---

## Repository contents

| File | Purpose |
|---|---|
| `captstone.html` | Assignment description and a first look at the raw data (provided by the course) |
| `EDA_take1.Rmd` | Exploratory data analysis: missing values, impossible readings, station maps, and covariate checks (events, wind, cloud cover, precipitation, gusts, visibility, pressure, humidity, dew point) |
| `STAT600_Capstone_Model1.Rmd` | **Main model.** Data cleaning, seasonal + ARMA model, neighbor-weighted LASSO correction, 2014 validation, leave-one-year-out CV, and diagnostics |
| `STAT600_Capstone_Model2.Rmd` | **Model 2 ("Option A"): seasonal variance.** Same structure as Model 1, but anomalies are rescaled by a seasonal SD curve so prediction intervals widen in winter and narrow in summer |

---

## How to run

1. Put `weather.csv` (and `weather.rda` if you're running the EDA) in the working directory.
2. Install the packages listed below.
3. Run **`STAT600_Capstone_Model1.Rmd` first**, then **`STAT600_Capstone_Model2.Rmd` in the same R session**. Model 2 reuses objects from Model 1 (`wx`, `train`, `valid`, `W`, `mod`, `sc`, `cv_res`, `season_basis`, `make_F`, `add_nbr`, and so on), and it stops with a list of whatever is missing. Every object Model 2 creates ends in `_sv`, so it doesn't overwrite anything from Model 1.

**Runtime:** fitting is slow. Each full pipeline fit runs 45 ARMA models (15 airports × 3 targets) plus 15 LASSO models (3 targets × 5 horizons). Leave-one-year-out CV repeats this 9 times, and the harmonic sensitivity check in Model 1 repeats it 4 more times. In Model 2, you can skip the CV sections by setting `RUN_LOYO_sv` and `RUN_LOYO_COVERAGE_sv` to `FALSE`.

### R packages

`tidyverse` (dplyr, tidyr, readr, ggplot2, lubridate), `forecast`, `glmnet`, `astsa`, `corrplot`, `ggrepel`, `airportr`, `knitr`, `scales`. The EDA also needs `sf`, `maps`, and `RColorBrewer`.

---

## Data cleaning (Model 1, first chunk)

- Reshape the wide file (one set of columns per airport) to long format: one row per station-date.
- Precipitation: `"T"` (trace) becomes 0.0001, missing becomes 0, and the single 999 code becomes the average of the neighboring days.
- Temperatures above 150°F or below −50°F (for example, 621207, 54112, and −1000) are set to NA and filled with the average of the nearest observed days. Station/variable pairs with 5 or fewer missing values are filled the same way.
- Days where mean > max are fixed by swapping the two values (about 96 wind-speed cases, 11 temperature cases, and 2 humidity cases).
- `Events` is split into 0/1 indicators: Fog, Rain, Snow, Thunderstorm, Hail, Tornado.
- Wind direction −1 becomes NA. Wind direction is encoded as `sin`/`cos` so the model treats it as circular.
- Cloud cover is rounded up to whole oktas, and values outside 0–8 are set to NA.
- Removed: `Max.Gust.SpeedMPH` (21,748 missing values), ORD and TTN (missing cloud cover), and LCK (records zero precipitation every day).
- Station coordinates come from `airportr`. AIY and UNV were added by hand.

---

## Model 1: Seasonal + ARMA + LASSO correction

The model is fit separately for each airport and target. It has three layers.

**1. Seasonal mean.** This is a linear trend plus K Fourier harmonic pairs in day of year (period 365.25). BIC across airports favored K = 3–5. We use **K = 6**, and a sensitivity check (K = 3, 4, 5, 6 on the 2014 validation year) showed RMSE barely changes with K.

**2. ARMA(3,1) errors.** The residual PACF cuts off around lag 3 and the ACF tails off. We compared AR(2), AR(3), ARMA(3,1), and ARMA(3,2) at DTW, LAX, BOS, and ATL using diagnostics and AIC/BIC. The model is fit with `forecast::Arima(order = c(3,0,1), xreg = season_basis(...))`. To forecast, the fitted model is applied to days 1–15 without re-estimating and run forward 5 days.

**3. LASSO correction.** This layer predicts the error left by layers 1–2 on days 16–20. One `cv.glmnet` model is fit per target × horizon (15 in total), pooled across airports. λ is chosen by leave-one-year-out CV. Days 1–15 of each month are summarized into one row per airport:
- **Own covariates:** for the temperatures and `Mean.Humidity`, `Mean.Dew.PointF`, `Mean.Sea.Level.PressureIn`, `Wind.sin`, `Wind.cos`, `CloudCover`, `PrecipitationIn`:
  - day 15 minus the 15-day average (`.dev`)
  - day 15 minus day 14 (`.chg`)
- **Events:** Fog, Rain, Snow, Thunderstorm, each as a day-15 indicator (`.last`) and the fraction of days 1–15 with that event (`.frac`).
- **Neighbor covariates:** a weighted average of the neighboring airports' `.dev` features. Weights are Gaussian in haversine distance, `w_ij = exp(−½ (d_ij / 500 km)²)`, normalized per row. We chose the 500 km bandwidth because correlation between airports' residuals drops below 0.5 at about that distance.

**Final forecast** = seasonal + ARMA forecast + LASSO correction.

Main functions: `fit_pipeline(train, W)`, `predict_pipeline(mod, newdata, W)`, `score_preds()`, `rmse_tab()`, `loyo_cv()`.

---

## Model 2: Seasonal (heteroscedastic) variance

Residual SD in winter is about **1.7×** the summer SD, so winter variance is about **3×** summer variance. That breaks the constant-variance assumption of the ARMA model. Model 2 rescales the anomalies by season:

```
y_t = mu(t) + sigma(day_t) * z_t
```

- `mu(t)`: seasonal mean (Fourier regression; `K_mean_sv`)
- `sigma(day)`: a smooth seasonal curve (K = 2 harmonics) fit to |residuals| and scaled so Var(z) = 1
- `z_t`: standardized anomaly, modeled as ARMA(3,1)

**Forecasting:** standardize days 1–15, forecast z, then convert back: `forecast = mu + sigma × z_hat`, with standard error `sigma × SE(z_hat)`. The LASSO correction layer is the same as in Model 1. Setting `lasso_scale_sv = TRUE` fits the LASSO to `err / sigma` instead of `err`.

**Findings so far:**
- After standardizing, the monthly SD of z stays between about 0.9 and 1.1 at every airport.
- Point-forecast RMSE is nearly identical to Model 1. This is expected, since rescaling and then converting back barely moves the point forecast.
- The improvement is in **95% prediction-interval calibration by season**, checked on 2014 and across LOYO folds.
- Slightly fewer Ljung-Box failures (on both residuals and squared residuals) than Model 1.

---

## Evaluation

- **Holdout:** train on 2005–2013, validate on 2014.
- **Leave-one-year-out CV:** each year from 2005 to 2013 is held out in turn.
- **Baselines compared:** seasonal only, seasonal + ARMA, full model (+ LASSO), and Model 2.
- **Breakdowns:** RMSE by target, forecast day (16–20), airport, month, season, and year. Separate plots for winter and summer.
- **Other findings:**
  - Errors are largest in winter and smallest in summer.
  - Day-to-day persistence (lag-1 autocorrelation) is about the same in every season.
  - Lag-3 persistence is higher in winter (about 0.31, vs. 0.19–0.25 in other seasons). Winter anomalies last longer, which matters most for days 18–20.

## Predicting the validation year

1. Load the validation file and run it through **the same cleaning steps** used for training (first chunk of Model 1), then through the feature step that builds `wx` (range variables and wind sin/cos).
2. Fit on all available years, then predict:

```r
mod_final <- fit_pipeline(filter(wx, year(Date) <= 2014), W)
preds     <- predict_pipeline(mod_final, validation_wx, W)   # 2,700 rows: Station, v, mo, h, date, armax, pred
```

3. `pred` is the submitted forecast. `armax` is the seasonal + ARMA forecast before the LASSO correction.

---