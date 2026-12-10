# ==============================================================================
# Climate data preparation, Figure 2 and Figure S2
# ------------------------------------------------------------------------------
# Builds the climate variables used in the germination and growth/mortality
# analyses and produces:
#   - Figure 2  : temperature, precipitation, number and timing of late frost
#                 events by site and year
#   - Figure S2 : correlation matrix of the climate variables (Bonferroni-
#                 corrected p-values)
#
# Method overview:
#   1. Observed temperature (field loggers) is gap-filled with ERA5 reanalysis
#      data, after correcting the ERA5 bias with a linear regression.
#      This is done at the daily scale (mean temperature) and at the hourly
#      scale (late frost events).
#   2. ERA5 precipitation is summed over the season.
#
# Inputs (in data/):
#   temperature/temperature.rds  observed temperature (sub-daily logger data)
#   era5/temperature.csv         ERA5 hourly temperature (Kelvin)
#   era5/precip.csv              ERA5 hourly precipitation (m)
# Outputs:
#   data/clim_germination.rds, data/clim_growth.rds
#   figures/temp_frost.png (Figure 2), figures/corr_plot.png (Figure S2)
# ==============================================================================

rm(list = ls())

library(tidyverse)  # dplyr, tidyr, ggplot2, readr, lubridate, ...
library(ggpubr)     # ggarrange()
library(here)       # project-relative paths

theme_set(theme_bw())


# ---- Settings ----------------------------------------------------------------

dir_data    <- here("data")
dir_figures <- here("figures")
dir.create(dir_figures, showWarnings = FALSE, recursive = TRUE)

# Sites ordered from south to north
site_order <- c("KIP", "KEK", "MON", "HED", "MUS")

site_coordinates <- data.frame(
  site      = c("MUS", "HED", "MON", "KEK", "KIP"),
  latitude  = c(49.932, 49.243, 48.460, 48.191, 46.740),
  longitude = c(-78.698, -78.311, -79.418, -79.112, -78.905)
)

growing_season_months   <- c("05", "06", "07", "08")  # growth/mortality experiment
germination_months      <- c("05", "06")              # germination experiment
bias_fit_temperature_range <- c(-10, 10)              # hourly range used to fit the frost bias model (deg C)
sensor_error_threshold  <- -10                        # observed daily/hourly values below this are treated as sensor errors


# ---- Load data ---------------------------------------------------------------

obs_temperature_raw <- readRDS(file.path(dir_data, "temperature.rds"))
era5_temperature    <- read_csv(file.path(dir_data, "temperature_era5.csv"))
era5_precipitation  <- read_csv(file.path(dir_data, "precipitation_era5.csv"))

era5_climate <- left_join(era5_temperature, era5_precipitation)


# ==============================================================================
# 1. Daily mean temperature and precipitation
# ==============================================================================

# ---- ERA5 (daily) ------------------------------------------------------------
# Daily mean temperature = mean of the daily minimum and maximum.
# ERA5 temperature is in Kelvin and precipitation in metres: convert to deg C and mm.
era5_daily <- era5_climate %>%
  mutate(date          = as.Date(time),
         temperature   = temperature - 273.15,
         precipitation = precip * 1000) %>%
  group_by(site, date) %>%
  summarize(temperature_era5   = (max(temperature) + min(temperature)) / 2,
            precipitation_era5 = sum(precipitation),
            .groups = "drop") %>%
  mutate(day   = format(date, "%d"),
         month = format(date, "%m"),
         year  = format(date, "%Y")) %>%
  filter(month %in% growing_season_months) %>%
  select(site, day, month, year, temperature_era5, precipitation_era5)

# ---- Observed (daily) --------------------------------------------------------
# Observed years are stored with two digits (e.g. "05"): convert to four digits.
obs_daily <- obs_temperature_raw %>%
  group_by(site, day, month, year) %>%
  summarize(temperature_obs = (max(temperature) + min(temperature)) / 2,
            .groups = "drop") %>%
  filter(month %in% growing_season_months) %>%
  mutate(year = paste0("20", year))

# ---- Join and correct ERA5 bias ----------------------------------------------
daily_joined <- full_join(era5_daily, obs_daily) %>%
  mutate(temperature_obs = case_when(temperature_obs < sensor_error_threshold ~ NA,
                                     .default = temperature_obs))

# Linear regression of observed on ERA5 temperature, used to correct ERA5
bias_model_daily <- lm(temperature_obs ~ temperature_era5, data = daily_joined)
print(summary(bias_model_daily))
print(summary(bias_model_daily)$r.squared)

daily_joined <- daily_joined %>%
  mutate(temperature_era5 = predict(bias_model_daily, newdata = daily_joined))

# Fill gaps in the observed series with bias-corrected ERA5 values
daily_climate <- daily_joined %>%
  mutate(temperature   = case_when(is.na(temperature_obs) ~ temperature_era5,
                                   .default = temperature_obs),
         precipitation = precipitation_era5) %>%
  select(site, day, month, year, temperature, precipitation)


# ==============================================================================
# 2. Late frost events (hourly temperature)
# ==============================================================================

# ---- Observed (hourly) -------------------------------------------------------
obs_hourly <- obs_temperature_raw %>%
  mutate(datetime = as.POSIXct(paste(year, month, day, hour, minute, second),
                               format = "%y %m %d %H %M %S", tz = "UTC"),
         time     = floor_date(datetime, "hour")) %>%
  group_by(site, time) %>%
  summarise(temperature_obs = mean(temperature, na.rm = TRUE),
            .groups = "drop")

# ---- ERA5 (hourly) -----------------------------------------------------------
era5_hourly <- era5_temperature %>%
  mutate(month            = format(time, "%m"),
         temperature_era5 = temperature - 273.15) %>%
  filter(month %in% growing_season_months) %>%
  select(site, time, temperature_era5)

# ---- Join and correct ERA5 bias ----------------------------------------------
# The bias model is fitted only on hours close to freezing, because this is the
# range that matters for frost detection.
hourly_joined <- full_join(era5_hourly, obs_hourly) %>%
  mutate(temperature_obs = case_when(temperature_obs < sensor_error_threshold ~ NA,
                                     .default = temperature_obs)) %>%
  filter(temperature_era5 >= bias_fit_temperature_range[1],
         temperature_era5 <= bias_fit_temperature_range[2])

bias_model_hourly <- lm(temperature_obs ~ temperature_era5, data = hourly_joined)
print(summary(bias_model_hourly))

hourly_joined <- hourly_joined %>%
  mutate(temperature_era5_corrected = predict(bias_model_hourly, newdata = hourly_joined),
         temperature_final = ifelse(is.na(temperature_obs),
                                    temperature_era5_corrected,
                                    temperature_obs))

# Daily minimum temperature at each site (observed, gap-filled with corrected ERA5)
daily_min_temperature <- hourly_joined %>%
  mutate(date = as.Date(time)) %>%
  group_by(site, date) %>%
  summarise(tmin = min(temperature_final), .groups = "drop")

# A frost event is a day with a minimum temperature below 0 deg C
frost_events_per_year <- daily_min_temperature %>%
  mutate(year = year(date)) %>%
  group_by(site, year) %>%
  summarise(n_frost = sum(tmin < 0), .groups = "drop")


# ==============================================================================
# 3. Climate variables for the germination and growth analyses
# ==============================================================================

# ---- Germination experiment (May-June) ---------------------------------------
clim_germination <- daily_climate %>%
  filter(month %in% germination_months) %>%
  group_by(site, year) %>%
  summarize(temperature   = mean(temperature),
            precipitation = sum(precipitation),
            .groups = "drop") %>%
  mutate(year = as.numeric(year)) %>%
  left_join(frost_events_per_year)

saveRDS(clim_germination, file.path(dir_data, "clim_germination.rds"))

# ---- Growth and mortality experiment (May-August) ----------------------------
# The 2006 value is replaced by the mean of the 2005 and 2006 seasons (per site);
# the 2005 season is then dropped. The grouping by site is required so that the
# 2005 values are taken from the same site.
clim_growth <- daily_climate %>%
  filter(month %in% growing_season_months) %>%
  group_by(site, year) %>%
  summarize(temperature   = mean(temperature, na.rm = TRUE),
            precipitation = sum(precipitation, na.rm = TRUE),
            .groups = "drop_last") %>%
  mutate(year = as.numeric(year)) %>%
  mutate(temperature = case_when(
    year == 2006 ~ (temperature[year == 2005] + temperature[year == 2006]) / 2,
    TRUE         ~ temperature),
    precipitation = case_when(
      year == 2006 ~ (precipitation[year == 2005] + precipitation[year == 2006]) / 2,
      TRUE         ~ precipitation)) %>%
  filter(year != 2005) %>%
  ungroup() %>%
  left_join(frost_events_per_year)

saveRDS(clim_growth, file.path(dir_data, "clim_growth.rds"))


# ==============================================================================
# 4. Figure 2
# ==============================================================================

# ---- Summary table by site and year ------------------------------------------
# "growth" = May-August, "germination" = May-June.
# Temperature error bars show +/- 1 SD of the daily mean temperatures.
climate_summary <- daily_climate %>%
  group_by(site, year) %>%
  summarize(
    temp_mean_growth        = mean(temperature, na.rm = TRUE),
    sd_temp_growth          = sd(temperature, na.rm = TRUE),
    temp_lower_growth       = temp_mean_growth - sd_temp_growth,
    temp_upper_growth       = temp_mean_growth + sd_temp_growth,
    temp_mean_germination   = mean(ifelse(month %in% germination_months, temperature, NA), na.rm = TRUE),
    sd_temp_germination     = sd(ifelse(month %in% germination_months, temperature, NA), na.rm = TRUE),
    temp_lower_germination  = temp_mean_germination - sd_temp_germination,
    temp_upper_germination  = temp_mean_germination + sd_temp_germination,
    precip_growth           = sum(precipitation, na.rm = TRUE),
    precip_germination      = sum(ifelse(month %in% germination_months, precipitation, 0)),
    .groups = "drop"
  ) %>%
  mutate(year = as.numeric(year)) %>%
  left_join(frost_events_per_year) %>%
  select(-starts_with("sd_temp_")) %>%
  mutate(site = factor(site, levels = site_order))

# Mean number of frost events per year (all sites), printed for reference
climate_summary %>%
  group_by(year) %>%
  summarize(mean_n_frost = mean(n_frost))

# ---- Long format for plotting ------------------------------------------------
temperature_long <- climate_summary %>%
  select(site, year, starts_with("temp_")) %>%
  pivot_longer(
    cols           = starts_with("temp_"),
    names_to       = c(".value", "model"),
    names_pattern  = "temp_(mean|lower|upper)_(.*)"
  )

precipitation_long <- climate_summary %>%
  select(site, year, precip_growth, precip_germination) %>%
  pivot_longer(
    cols         = starts_with("precip_"),
    names_to     = "model",
    names_prefix = "precip_",
    values_to    = "mean"
  )

# ---- Background shading: location relative to the sugar maple range ----------
range_labels <- c("within or", "north of the current sugar maple range")

range_bands_x <- data.frame(xmin = c(0, 2), xmax = c(2, 6), Site = range_labels)
range_bands_x$Site <- factor(range_bands_x$Site, levels = range_labels)

# Same bands for plots with sites on the y axis
range_bands_y <- data.frame(ymin = c(0, 2), ymax = c(2, 6), Site = range_labels)
range_bands_y$Site <- factor(range_bands_y$Site, levels = range_labels)

# Shared colours for the two experiments
experiment_colors <- c("growth" = "#1b9e77", "germination" = "#d95f02")

# Shared text sizes
text_theme <- theme(
  strip.text   = element_text(size = 12),
  axis.text    = element_text(size = 12),
  axis.title   = element_text(size = 14),
  legend.title = element_text(size = 12),
  legend.text  = element_text(size = 12)
)

# ---- Figure 2a: temperature --------------------------------------------------
annotations_temperature <- data.frame(
  year  = 2005,
  site  = c("KIP", "KIP"),
  mean  = c(30, 10),
  model = c("growth", "germination"),
  label = c("Growth and mortality\nexperience", "Germination experience")
)

plot_temperature <- ggplot(
  data = temperature_long,
  aes(x = site, y = mean, ymin = lower, ymax = upper, color = model, shape = model)
) +
  geom_rect(data = range_bands_x,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  geom_errorbar(position = position_dodge(width = 0.5), width = 0.2) +
  geom_text(data = annotations_temperature,
            aes(x = site, y = mean, label = label, color = model),
            inherit.aes = FALSE, size = 3.5, hjust = 0, fontface = "bold") +
  scale_color_manual(values = experiment_colors) +
  facet_wrap(~year) +
  ylab("Temperature (in °C)") +
  xlab(NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  text_theme +
  coord_cartesian(ylim = c(0, 32)) +
  guides(color = "none", fill = "none", shape = "none")

# ---- Figure 2b: precipitation ------------------------------------------------
annotations_precipitation <- data.frame(
  year  = 2005,
  site  = c("KIP", "KIP"),
  mean  = c(350, 75),
  model = c("growth", "germination"),
  label = c("Growth and mortality\nexperience", "Germination experience")
)

plot_precipitation <- ggplot(
  data = precipitation_long,
  aes(x = site, y = mean, color = model, shape = model)
) +
  geom_rect(data = range_bands_x,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  geom_point(size = 2) +
  scale_color_manual(values = experiment_colors) +
  geom_text(data = annotations_precipitation,
            aes(x = site, y = mean, label = label, color = model),
            inherit.aes = FALSE, size = 3.5, hjust = 0, fontface = "bold") +
  facet_wrap(~year) +
  ylab("Precipitation (in mm)") +
  xlab(NULL) +
  ylim(0, NA) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  text_theme +
  guides(color = "none", fill = "none", shape = "none")

# ---- Figure 2c: number of frost events ---------------------------------------
plot_frost_count <- ggplot(data = climate_summary, aes(x = site, y = n_frost)) +
  geom_rect(data = range_bands_x,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  geom_point(size = 2) +
  facet_wrap(~year) +
  ylab("# of frost events") +
  xlab(NULL) +
  ylim(0, NA) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom") +
  text_theme

# ---- Figure 2d: timing of frost events within the season ---------------------
frost_days <- daily_min_temperature %>%
  filter(tmin < 0) %>%
  mutate(year = year(date),
         var  = "Frost events in sites",
         site = factor(site, levels = site_order))

# Set all dates to the same dummy year so that every year shares one calendar
# axis (the real year is kept in `year` and used for faceting)
year(frost_days$date) <- 2005

plot_frost_timing <- ggplot(frost_days, aes(x = date, y = site)) +
  geom_rect(data = range_bands_y,
            aes(ymin = ymin, ymax = ymax,
                xmin = as.Date("2004-05-01"), xmax = as.Date("2006-06-30"),
                fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  ylab(NULL) +
  xlab(NULL) +
  geom_point(shape = 3) +
  facet_grid(var ~ year, scales = "free_x") +
  coord_cartesian(xlim = c(as.Date("2005-05-01"), as.Date("2005-06-30"))) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom") +
  text_theme

# ---- Assemble and save Figure 2 ----------------------------------------------
figure_2 <- ggarrange(plot_temperature, plot_precipitation,
                      plot_frost_count, plot_frost_timing,
                      common.legend = TRUE, legend = "bottom",
                      nrow = 4, ncol = 1,
                      labels = c("a", "b", "c", "d"),
                      align = "v") +
  bgcolor("white") +
  border("white")

ggsave(plot = figure_2,
       filename = file.path(dir_figures, "temp_frost.png"),
       width = 7, height = 11)


# ==============================================================================
# 5. Figure S2: correlation matrix of climate variables
# ==============================================================================

# One row per site x year, with readable labels for the plot
climate_for_correlation <- left_join(site_coordinates, climate_summary) %>%
  select(all_of(c(
    "Mean temperature growth\nexperiment (in °C)"        = "temp_mean_growth",
    "Mean temperature germination\nexperiment (in °C)"   = "temp_mean_germination",
    "Precipitation growth\nexperiment (in mm)"           = "precip_growth",
    "Precipitation germination\nexperiment (in mm)"      = "precip_germination",
    "# of frost events"                                  = "n_frost",
    "Latitude"                                           = "latitude"
  )))

# Pairwise correlations with Bonferroni-adjusted p-values
compute_correlation_table <- function(data, method = "pearson") {
  variable_names <- colnames(data)
  
  results <- expand.grid(var1 = variable_names, var2 = variable_names,
                         stringsAsFactors = FALSE) %>%
    rowwise() %>%
    mutate(
      test  = list(cor.test(data[[var1]], data[[var2]], method = method)),
      r     = unname(test$estimate),
      p_raw = test$p.value
    ) %>%
    ungroup() %>%
    mutate(var1 = factor(var1, levels = variable_names),
           var2 = factor(var2, levels = variable_names))
  
  results$p_bonferroni <- p.adjust(results$p_raw, method = "bonferroni")
  results
}

correlation_table <- compute_correlation_table(climate_for_correlation) %>%
  mutate(
    r_label = sprintf("%.2f", r),
    p_label = ifelse(p_bonferroni < 0.001,
                     "p<0.001",
                     sprintf("p=%.3f", p_bonferroni))
  )

correlation_plot <- ggplot(correlation_table, aes(x = var1, y = var2, fill = r)) +
  geom_tile(color = "white") +
  # Correlation coefficient (black)
  geom_text(aes(label = r_label), color = "black", size = 4, vjust = -0.3) +
  # Bonferroni-adjusted p-value (red)
  geom_text(aes(label = p_label), color = "red", size = 3, vjust = 1.2) +
  scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#2166AC",
                       midpoint = 0, limits = c(-1, 1), name = "Correlation") +
  coord_equal() +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        axis.title  = element_blank(),
        panel.grid  = element_blank())

ggsave(plot = correlation_plot,
       filename = file.path(dir_figures, "corr_plot.png"),
       width = 7, height = 7, dpi = 1000)