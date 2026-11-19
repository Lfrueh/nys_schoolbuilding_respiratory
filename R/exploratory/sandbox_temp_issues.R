# 1. Pick the pieces (inline, or reuse names from temp_var_specs / temp_lag_specs)
lag_cols <- paste0("temp_min_lag", 0:14)           # lag window (here 0-6)
argvar   <- list(fun = "ns", df = 3)              # exposure-response
arglag   <- list(fun = "ns", df = 3)              # lag-response
# or: argvar <- temp_var_specs[["ns3"]]; arglag <- temp_lag_specs[["lin"]]


# Asthma only (resp_group "asthma"); asthma_exacerbation is a further subset
dat <- expo |>
  filter(resp_group == "asthma")
# dat <- expo |> filter(summer_months == 0, resp_icd_cat == "infectious")
# dat <- expo |> filter(summer_months == 0, asthma_exacerbation)

m    <- fit_cb(dat, lag_cols, argvar, arglag)

# 3. Choose the reference and the grid yourself
REF <- 10                                         # any temperature inside the data
at  <- sort(unique(c(seq(-10, 20, by = 0.5), REF, 0, 20)))
pred <- predict_cb(m, cen = REF, at = at)


pred <- predict_cb(m, cen = REF, at = at)
plot_er(pred, xlab = TEMP_XLAB)


expo_pct <- expo |>
  filter(!is.na(temp_min_lag14)) |>
  mutate(
    across(all_of(lag_cols),
           \(x) 100 * ecdf(temp_min_lag0)(x),
           .names = "tpct_{.col}"),
    .by = county_fips
  )

dat <- expo_pct |> filter(resp_group == "asthma", tpct_temp_min_lag0>3, tpct_temp_min_lag0<97)

lag_cols <- paste0("temp_min_lag", 0:3)
pct_cols <- paste0("tpct_", lag_cols)


m    <- fit_cb(dat, pct_cols, list(fun = "ns", df = 3), list(fun = "ns", df = 3))
REF  <- 50
at   <- sort(unique(c(seq(-10, 20, by = 0.5), REF, 0, 20)))   # include 0 and 20 
pred <- predict_cb(m, cen = REF, at = at)
plot_er(pred, xlab = "County-specific percentile of daily minimum temperature")
plot_lag(pred, at = c(0, 20),                 # two panels
         at_labels = c("0 °C", "20 °C"))




# One case per stratum, and how many controls
expo |> count(stratum_id, wt = case) |> count(n)                   # expect all n == 1
expo |> count(stratum_id) |> count(n)                              # rows per stratum (1 case + k controls)

# Within a stratum: same BG, same month, same weekday, same outcome label
expo |>
  summarise(
    n_bg      = n_distinct(bg_id),
    n_month   = n_distinct(format(ccdate, "%Y-%m")),
    n_wday    = n_distinct(lubridate::wday(ccdate)),
    n_outcome = n_distinct(resp_group),
    .by = stratum_id
  ) |>
  summarise(across(starts_with("n_"), \(x) mean(x == 1)))          # expect all 1

# Temp by month
expo |>
  mutate(month = lubridate::month(ccdate, label = TRUE)) |>
  summarise(
    n = n(), pct_missing = 100 * mean(is.na(temp_min_lag0)),
    mean = mean(temp_min_lag0, na.rm = TRUE),
    min = min(temp_min_lag0, na.rm = TRUE),
    p5 = quantile(temp_min_lag0, .05, na.rm = TRUE),
    p95 = quantile(temp_min_lag0, .95, na.rm = TRUE),
    max = max(temp_min_lag0, na.rm = TRUE),
    .by = month
  ) |> arrange(month)


# Asthma cases
asthma <- expo |> filter(case == 1, resp_group == "asthma")

asthma |> count(month = lubridate::month(ccdate, label = TRUE)) |>
  ggplot(aes(month, n)) + geom_col()          # expect summer trough, fall and spring peaks

asthma |> count(year = lubridate::year(ccdate)) |> arrange(year)
asthma |> count(wday = lubridate::wday(ccdate, label = TRUE))   # weekday vs weekend pattern


# Tempa across months
expo |>
  filter(case == 1, resp_group == "asthma") |>
  mutate(ym = lubridate::floor_date(ccdate, "month")) |>
  summarise(n_cases = n(), mean_temp = mean(temp_min_lag0, na.rm = TRUE), .by = ym) |>
  ggplot(aes(mean_temp, n_cases)) + geom_point() + geom_smooth(se = FALSE)


# Same BG-day should always have the same value
expo |> distinct(bg_id, ccdate, temp_min_lag0) |>
  count(bg_id, ccdate) |> filter(n > 1)                           # expect 0 rows

# Lag 1 on day d+1 must equal lag 0 on day d (same BG)
chk <- expo |> distinct(bg_id, ccdate, temp_min_lag0, temp_min_lag1)
a <- chk |> select(bg_id, ccdate, t0 = temp_min_lag0)
b <- chk |> transmute(bg_id, ccdate = ccdate - 1, t1_next = temp_min_lag1)
inner_join(a, b, by = c("bg_id", "ccdate")) |>
  summarise(n = n(), n_mismatch = sum(abs(t0 - t1_next) > 1e-6, na.rm = TRUE))

expo |>
  summarise(rng = max(temp_min_lag0) - min(temp_min_lag0), .by = stratum_id) |>
  summarise(median = median(rng, na.rm = TRUE),
            p90 = quantile(rng, .9, na.rm = TRUE),
            max = max(rng, na.rm = TRUE))



# Data: asthma, school-year months, plus day of year
dat <- expo |>
  filter(summer_months == 0, resp_group == "asthma") |>
  mutate(yday = lubridate::yday(ccdate))

# Day-of-year smooth as extra columns. df = 6 lets the within-month slope
# differ by season (rising in spring, falling in autumn); try 3 and 9 too.
add_yday <- function(d, df = 6) {
  yd <- splines::ns(d$yday, df = df)
  colnames(yd) <- paste0("yd", seq_len(df))
  bind_cols(d, as_tibble(unclass(yd)))
}
dat_yd  <- add_yday(dat, df = 6)
yd_cols <- paste0("yd", 1:6)

# Lag windows
lag14 <- paste0("temp_min_lag", 0:14)
lag6  <- paste0("temp_min_lag", 0:6)

argvar <- list(fun = "ns", df = 3)
arglag <- list(fun = "ns", df = 3)

fits <- list(
  "Lags 0-14"          = fit_cb(dat,    lag14, argvar, arglag),
  "Lags 0-14 + yday"   = fit_cb(dat_yd, lag14, argvar, arglag, adjust_cols = yd_cols),
  "Lags 0-6"           = fit_cb(dat,    lag6,  argvar, arglag),
  "Lags 0-6 + yday"    = fit_cb(dat_yd, lag6,  argvar, arglag, adjust_cols = yd_cols)
)

REF  <- 10
at   <- sort(unique(c(seq(-10, 20, by = 0.5), REF, 0, 20)))
preds <- map(fits, \(m) predict_cb(m, cen = REF, at = at))

plot_er(preds, xlab = TEMP_XLAB)

# Numbers for a few temperatures
map(fits, \(m) rr_at(m, cen = REF, at = c(0, 20))) |> list_rbind(names_to = "model")


yd12  <- add_yday(dat, df = 12)
cols12 <- paste0("yd", 1:12)

fits2 <- list(
  "yday df 6"  = fits[["Lags 0-6 + yday"]],
  "yday df 12" = fit_cb(yd12, lag6, argvar, arglag, adjust_cols = cols12),
  "Excl. September (yday df 6)" =
    fit_cb(filter(dat_yd, lubridate::month(ccdate) != 9),
           lag6, argvar, arglag, adjust_cols = yd_cols)
)
preds2 <- map(fits2, \(m) predict_cb(m, cen = REF, at = at))
plot_er(preds2, xlab = TEMP_XLAB)



by_month <- map(setNames(1:12, month.abb), \(mo) {
  d <- filter(dat_yd, lubridate::month(ccdate) != mo)
  m <- fit_cb(d, lag6, argvar, arglag, adjust_cols = yd_cols)
  rr_at(m, cen = REF, at = c(0, 20))
}) |> list_rbind(names_to = "month_left_out")

print(by_month, n = Inf)

# September heat confounding -- should either exclude or add an indicator for day of week in sep. 
ggplot(by_month) +
  geom_point(aes(x = month_left_out, y = rr)) +
  geom_errorbar(aes(x = month_left_out, ymin = lo, ymax = hi)) + 
  facet_wrap(~to)


# Inpatients vs outpatients
asthma <- expo |> filter(resp_group == "asthma")

# Every stratum should have one patient type
asthma |> summarise(n_types = n_distinct(inpt), .by = stratum_id) |> count(n_types)

# Cases by type and year
asthma |> filter(case == 1) |>
  count(year = lubridate::year(ccdate), patient = if_else(inpt == 1, "Inpatient", "Outpatient")) |>
  tidyr::pivot_wider(names_from = patient, values_from = n)

dat_yd <- asthma |>
  mutate(yday = lubridate::yday(ccdate)) |>
  add_yday(df = 6)
yd_cols <- paste0("yd", 1:6)

lag6   <- paste0("temp_min_lag", 0:6)
argvar <- list(fun = "ns", df = 3)
arglag <- list(fun = "ns", df = 3)
REF    <- 10
at     <- sort(unique(c(seq(-10, 20, by = 0.5), REF, 0, 20)))

fit_type <- \(d) fit_cb(d, lag6, argvar, arglag, adjust_cols = yd_cols)

fits_type <- list(
  "Outpatient" = fit_type(filter(dat_yd, inpt == 0)),
  "Inpatient"  = fit_type(filter(dat_yd, inpt == 1))
)
preds_type <- map(fits_type, \(m) predict_cb(m, cen = REF, at = at))

plot_er(preds_type, xlab = TEMP_XLAB)

# RR at cold and warm points, with CIs
map(fits_type, \(m) rr_at(m, cen = REF, at = c(0, 20))) |>
  list_rbind(names_to = "patient")
