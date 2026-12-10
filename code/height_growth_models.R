# ==============================================================================
# Sugar maple height growth: mixed-effects models and figures
# ------------------------------------------------------------------------------
# Models the annual height growth of sugar maple seedlings (linear mixed model
# on log(growth + 1)) as a function of latitude, initial light treatment, seedling
# height and climate (temperature, precipitation, number of late frost events),
# then produces:
#   - Figure 6 : predicted growth vs. each climate variable (panels a-d)
#   - Figure 7 : fitted vs. observed growth by site and light level
#   - SI       : model diagnostics
#
# Workflow:
#   1. Clean the height data (cold injuries -> zero growth, dead seedlings removed)
#   2. Compute annual growth and join the climate variables
#   3. Select the random-effect structure (AIC), then the fixed effects (AICc)
#   4. Inspect the selected model and plot its predictions
#
# Inputs:
#   data/height.xlsx           seedling heights (columns "HT 2005" to "HT 2007")
#   data/clim_growth.rds       climate variables (see climate_figure2_figS1.R)
#   code/diagonistic_plot_function.R   defines diagnostic_plots()
# Outputs (in figures/):
#   SI_diag_plot_growth.png, growth_clim_effect.png, growth_site_effect.png
# ==============================================================================

rm(list = ls())

library(tidyverse)
library(readxl)     # read_excel()
library(lme4)       # lmer()
library(lmerTest)   # loaded after lme4 so that lmer() gives p-values in summary()/anova()
library(MuMIn)      # r.squaredGLMM()
library(AICcmodavg) # aictab()
library(ggeffects)  # ggpredict()
library(ggpubr)     # ggarrange()

theme_set(theme_bw())


# ---- Settings ----------------------------------------------------------------

dir_data    <- here::here("data")
dir_figures <- here::here("figures")
dir_code    <- here::here("code")
dir.create(dir_figures, showWarnings = FALSE, recursive = TRUE)

# Sites ordered from south to north
site_order <- c("KIP", "KEK", "MON", "HED", "MUS")

site_coordinates <- data.frame(
  site      = c("MUS", "HED", "MON", "KEK", "KIP"),
  latitude  = c(49.932, 49.243, 48.460, 48.191, 46.740),
  longitude = c(-78.698, -78.311, -79.418, -79.112, -78.905)
)

# Light treatments: code in the field data -> label
light_labels <- c("SH-3" = "Dense-canopy", "SH-2" = "Intermediate", "SH-1" = "Open-canopy")

# Ranges used for the prediction curves (hard-coded)
temperature_range    <- c(17.7, 21.1)   # growing-season mean temperature (deg C)
precipitation_values <- c(316, 330, 383) # precipitation levels shown in Figure 6d (mm)

# Background shading: location relative to the sugar maple range
range_labels <- c("within or", "north of the current sugar maple range")
range_bands  <- data.frame(xmin = c(0, 2), xmax = c(2, 6), Site = range_labels)
range_bands$Site <- factor(range_bands$Site, levels = range_labels)


# ==============================================================================
# 1. Height data cleaning
# ==============================================================================
# Height codes in the field data: "c" = cold injury, "d" and "m" = dead.
# A cold-injured seedling is given the height of the previous year (zero growth).
# Dead seedlings are removed from the year of death onwards.

height_raw <- read_excel(file.path(dir_data, "height.xlsx"))
head(height_raw)

height_long <- height_raw %>%
  pivot_longer(cols = c(`HT 2005`, `HT 2006`, `HT 2007`),
               names_to = "year", values_to = "height") %>%
  mutate(year = gsub("HT ", "", year),
         height_or_status = case_when(height == "c" ~ "cold injury",
                                      height == "d" ~ "dead",
                                      height == "m" ~ "dead",
                                      .default = height))

# Rows are ordered by year within each seedling (so lag() is the previous year)
height_clean <- height_long %>%
  group_by(site, seedling_ID, light, block) %>%
  # Cold injury: take the previous year's value. If the seedling is cold-injured
  # in every year (or in its first year), there is no value to carry over -> NA
  mutate(height_filled = case_when(
    height_or_status == "cold injury" & any(height_or_status != "cold injury") ~ lag(height_or_status),
    height_or_status == "cold injury" & all(height_or_status == "cold injury") ~ NA_character_,
    TRUE ~ height_or_status
  )) %>%
  # Once a seedling is dead, it stays dead in the following years
  mutate(height_filled = {
    filled <- height_filled
    for (i in seq_along(filled)[-1]) {
      if (!is.na(filled[i - 1]) && filled[i - 1] == "dead") filled[i] <- "dead"
    }
    filled
  }) %>%
  # Consecutive cold injuries: carry the (already filled) previous value again
  mutate(height_filled = case_when(
    height_filled == "cold injury" & any(height_filled != "cold injury") ~ lag(height_filled),
    TRUE ~ height_filled
  )) %>%
  # Dead seedlings have no height
  mutate(height_final = case_when(height_filled == "dead" ~ NA_character_,
                                  TRUE ~ height_filled)) %>%
  dplyr::select(site, seedling_ID, light, block, year,
                height_or_status, height = height_final) %>%
  na.omit()


# ==============================================================================
# 2. Annual growth and climate data
# ==============================================================================

# Growth = height difference between two consecutive measurements.
# The 2005-2006 interval spans two growing seasons, so it is divided by 2 to get
# an annual value (consistent with the averaged 2005-2006 climate in
# climate_figure2_figS1.R). There is no growth value for 2005 (first measurement).
growth_data <- height_clean %>%
  group_by(site, seedling_ID, block, light) %>%
  mutate(growth = as.numeric(height) - lag(as.numeric(height)),
         growth = case_when(year == "2006" ~ growth / 2,
                            year == "2007" ~ growth)) %>%
  na.omit() %>%
  ungroup()

climate_growth <- readRDS(file.path(dir_data, "clim_growth.rds")) %>%
  mutate(year = as.character(year)) %>%
  rename(nb_late_frost_event = n_frost)

# Join climate, build unique seedling and site x block identifiers (random effects)
growth_data <- growth_data %>%
  left_join(climate_growth, by = join_by(site, year)) %>%
  na.omit() %>%
  mutate(seedling_ID = paste(site, seedling_ID, light, block, sep = "_"),
         site_block  = paste0(site, "_", block),
         height      = as.numeric(height)) %>%
  na.omit()

growth_data <- growth_data %>%
  mutate(light = factor(unname(light_labels[light]),
                        levels = c("Dense-canopy", "Intermediate", "Open-canopy"))) %>%
  left_join(select(site_coordinates, site, latitude), by = "site") %>%
  mutate(site = factor(site, levels = site_order))


# ==============================================================================
# 3. Random-effect structure selection (fixed effects held constant)
# ==============================================================================

re_block_seedling_year <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block) + (1 | seedling_ID) + (1 | year),
  data = growth_data)

re_block_seedling <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

re_block <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block),
  data = growth_data)

re_none <- lm(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation),
  data = growth_data)

aic_random_effects <- data.frame(
  random_effects = c("site_block + seedling_ID + year", "site_block + seedling_ID",
                     "site_block", "none"),
  AIC = c(AIC(re_block_seedling_year), AIC(re_block_seedling),
          AIC(re_block), AIC(re_none))
)
aic_random_effects


# ==============================================================================
# 4. Fixed-effect selection (random effects: site_block and seedling_ID)
# ==============================================================================
# Candidate models, from the most to the least complex.

# 1. All main effects + temperature x precipitation + light x (height, temperature,
#    precipitation, frost)
fe_model_1 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(height) + light:scale(temperature) +
    light:scale(precipitation) + light:scale(nb_late_frost_event) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 2. Without light x frost
fe_model_2 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(height) + light:scale(temperature) +
    light:scale(precipitation) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 3. Without light x frost and light x precipitation
fe_model_3 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(height) + light:scale(temperature) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 4. Light x height only
fe_model_4 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(height) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 5. Main effects + temperature x precipitation
fe_model_5 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    scale(temperature):scale(precipitation) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 6. Main effects only
fe_model_6 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 7. Without frost
fe_model_7 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) + scale(precipitation) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 8. Latitude + height + light + temperature
fe_model_8 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    scale(temperature) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 9. Latitude + height + light
fe_model_9 <- lmer(
  log(growth + 1) ~ latitude + scale(height) + light +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 10. Latitude + height
fe_model_10 <- lmer(
  log(growth + 1) ~ latitude + scale(height) +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 11. Latitude only
fe_model_11 <- lmer(
  log(growth + 1) ~ latitude +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

# 12. Null model (intercept only)
fe_model_12 <- lmer(
  log(growth + 1) ~ 1 +
    (1 | site_block) + (1 | seedling_ID),
  data = growth_data)

candidate_models <- list(
  fe_model_1  = fe_model_1,
  fe_model_2  = fe_model_2,
  fe_model_3  = fe_model_3,
  fe_model_4  = fe_model_4,
  fe_model_5  = fe_model_5,
  fe_model_6  = fe_model_6,
  fe_model_7  = fe_model_7,
  fe_model_8  = fe_model_8,
  fe_model_9  = fe_model_9,
  fe_model_10 = fe_model_10,
  fe_model_11 = fe_model_11,
  fe_model_12 = fe_model_12
)

# AICc table used to choose the final model
aictab(candidate_models)

selected_model <- fe_model_1  # model retained from the AICc table above


# ==============================================================================
# 5. Selected model: summary, diagnostics, R2
# ==============================================================================

summary(selected_model)

# Residual diagnostics (SI figure)
source(file.path(dir_code, "diagonistic_plot_function.R"))  # defines diagnostic_plots()

ggsave(plot = diagnostic_plots(selected_model, growth_data),
       filename = file.path(dir_figures, "SI_diag_plot_growth.png"),
       width = 8, height = 10)

# Type III ANOVA of the model with all effects
anova(selected_model)

# Marginal (fixed effects) and conditional (fixed + random effects) R2
r2 <- r.squaredGLMM(selected_model)
r2


# ==============================================================================
# 6. Figure 6: predicted growth for each climate variable
# ==============================================================================

# Shared legend layout: title on top, one row
legend_guide <- guide_legend(title.position = "top", title.hjust = 0.5,
                             nrow = 1, byrow = TRUE)

# Prediction curve with confidence ribbon.
# grouped = TRUE draws one curve per group (light level or precipitation level).
plot_prediction <- function(prediction, x_label, y_label = NULL, grouped = TRUE,
                            legend_title = "Light treatment", axis_title_size = 14) {
  mapping <- if (grouped) {
    aes(x = x, y = predicted, color = group, fill = group, linetype = group)
  } else {
    aes(x = x, y = predicted)
  }
  
  p <- ggplot(prediction, mapping) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
    labs(x = x_label, y = y_label) +
    coord_cartesian(ylim = c(0, 80)) +
    theme_minimal() +
    theme(strip.text.x = element_text(size = 12),
          axis.text    = element_text(size = 12),
          axis.title   = element_text(size = axis_title_size),
          legend.title = element_text(size = 14),
          legend.text  = element_text(size = 12),
          legend.position  = "bottom",
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA)) +
    guides(color = legend_guide, fill = legend_guide)
  
  if (grouped) {
    p <- p + labs(color = legend_title, fill = legend_title, linetype = legend_title)
  }
  p
}

temperature_term <- sprintf("temperature [%.1f:%.1f by=0.1]",
                            temperature_range[1], temperature_range[2])

# Figure 6a: temperature x light
prediction_temperature <- ggpredict(selected_model, terms = c(temperature_term, "light"))
plot_temperature_effect <- plot_prediction(
  prediction_temperature,
  x_label = "Temperature (in °C)",
  y_label = "Height growth (cm.year⁻¹)",
  axis_title_size = 13)

# Figure 6b: precipitation (one curve; light not shown)
prediction_precipitation <- ggpredict(selected_model, terms = "precipitation [all]")
plot_precipitation_effect <- plot_prediction(
  prediction_precipitation,
  x_label = "Precipitation (in mm)",
  grouped = FALSE)

# Figure 6c: late frost events x light
prediction_frost <- ggpredict(selected_model, terms = c("nb_late_frost_event [all]", "light"))
plot_frost_effect <- plot_prediction(
  prediction_frost,
  x_label = "# late frost events")

# Figure 6d: temperature x precipitation
precipitation_term <- sprintf("precipitation [%s]", paste(precipitation_values, collapse = ", "))
prediction_temp_precip <- ggpredict(selected_model, terms = c(temperature_term, precipitation_term))
plot_temp_precip_effect <- plot_prediction(
  prediction_temp_precip,
  x_label = "Temperature",
  legend_title = "Precipitation (in mm)") +
  scale_color_viridis_d() +
  scale_fill_viridis_d()

# Panels a-c share the light legend; panel d has its own legend
figure_6_abc <- ggarrange(
  plot_temperature_effect, plot_precipitation_effect, plot_frost_effect,
  ncol = 3, nrow = 1,
  common.legend = TRUE, legend = "bottom",
  labels = c("a", "b", "c"),
  label.x = c(0, -0.04, -0.04),
  label.y = c(1, 1, 1)
) +
  bgcolor("white") +
  border("white")

figure_6 <- ggarrange(
  figure_6_abc,
  ggarrange(plot_temp_precip_effect, labels = "d", label.x = -0.04, label.y = 1),
  ncol = 2, nrow = 1, widths = c(0.75, 0.25))

ggsave(plot = figure_6,
       filename = file.path(dir_figures, "growth_clim_effect.png"),
       width = 11, height = 4)


# ==============================================================================
# 7. Figure 7: fitted vs. observed growth by site and light level
# ==============================================================================

# Fitted values back-transformed from log(growth + 1) to cm per year
growth_data$fitted <- unname(exp(predict(selected_model, newdata = growth_data,
                                         type = "response")) - 1)

# Mean and SD of fitted values across seedlings
fitted_by_site <- growth_data %>%
  group_by(site, light) %>%
  summarize(mean = mean(fitted),
            sd   = sd(fitted),
            .groups = "drop") %>%
  rename(`Light level` = light)

# Observed median growth
observed_by_site <- growth_data %>%
  group_by(site, light) %>%
  summarize(median_growth = median(growth),
            .groups = "drop") %>%
  rename(`Light level` = light)

plot_site_effect <- ggplot() +
  geom_rect(data = range_bands,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  geom_point(data = fitted_by_site,
             aes(x = site, y = mean)) +
  geom_errorbar(data = fitted_by_site,
                aes(x = site, ymin = mean - sd, ymax = mean + sd)) +
  geom_point(data = observed_by_site,
             aes(x = site, y = median_growth),
             color = "red", shape = 3, size = 3) +
  facet_wrap(~`Light level`) +
  ylab("Height growth (cm.year⁻¹)") +
  xlab("Sites") +
  theme(strip.text.x = element_text(size = 12),
        axis.text    = element_text(size = 12),
        axis.title   = element_text(size = 14),
        legend.title = element_text(size = 12),
        legend.text  = element_text(size = 12),
        legend.position  = "bottom",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA))

plot_site_effect

ggsave(plot = plot_site_effect,
       filename = file.path(dir_figures, "growth_site_effect.png"),
       width = 8, height = 4)