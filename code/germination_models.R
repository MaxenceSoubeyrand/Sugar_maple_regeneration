# ==============================================================================
# Sugar maple germination: mixed-effects models and figures
# ------------------------------------------------------------------------------
# Models the germination rate of sugar maple seeds (binomial GLMM) as a function
# of latitude, light treatment and climate (temperature, precipitation, number
# of late frost events), then produces:
#   - Figure 3 : predicted germination vs. each climate variable, by light level
#   - Figure 4 : model-fitted vs. observed germination by site and light level
#   - SI       : model diagnostics and observed germination by year
#
# Workflow:
#   1. Select the random-effect structure (AIC)
#   2. Select the fixed-effect structure among candidate models (AICc)
#   3. Inspect the selected model (summary, Anova, R2, diagnostics)
#   4. Plot predictions
#
# Inputs:
#   data/germination.xlsx       germination counts (out of 100 seeds per plot)
#   data/clim_germination.rds   climate variables (see climate_figure2_figS1.R)
#   code/diagonistic_plot_function.R   defines diagnostic_plots()
# Outputs (in figures/):
#   SI_diag_plot_germ.png, germination_interaction_effect.png,
#   germination_site_effect.png, SI_germ_year.png
# ==============================================================================

rm(list = ls())

Sys.setlocale("LC_TIME", "en_US.UTF-8")  # English month/day names in plots

library(tidyverse)
library(readxl)     # read_excel()
library(lme4)       # glmer()
library(car)        # Anova()
library(AICcmodavg) # aictab()
library(MuMIn)      # r.squaredGLMM()
library(ggeffects)  # ggpredict()
library(ggpubr)     # ggarrange()
library(DHARMa)     # residual diagnostics (may be used by diagnostic_plots())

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

# Light treatments: percentage of full light -> label
light_levels <- c("10", "30", "100")
light_labels <- c("Dense-canopy", "Intermediate", "Open-canopy")

# Background shading: location relative to the sugar maple range
range_labels <- c("within or", "north of the current sugar maple range")
range_bands  <- data.frame(xmin = c(0, 2), xmax = c(2, 6), Site = range_labels)
range_bands$Site <- factor(range_bands$Site, levels = range_labels)


# ---- Load and prepare data ---------------------------------------------------

# `germination` is the number of germinated seeds out of 100 per plot
germination_data <- read_excel(file.path(dir_data, "germination.xlsx")) %>%
  mutate(year  = as.character(year),
         site  = factor(site, levels = site_order),
         light = factor(light, levels = light_levels, labels = light_labels))
head(germination_data)

climate_germination <- readRDS(file.path(dir_data, "clim_germination.rds")) %>%
  mutate(year = as.character(year)) %>%
  rename(nb_late_frost_event = n_frost)

# Join climate, add latitude and the site x block identifier (random effect).
# Note: na.omit() drops every row with a missing value in any column.
germination_data <- germination_data %>%
  left_join(climate_germination, by = join_by(site, year)) %>%
  na.omit() %>%
  mutate(site_block = paste0(site, "_", block)) %>%
  left_join(select(site_coordinates, site, latitude), by = "site") %>%
  mutate(site = factor(site, levels = site_order))

# Mean germination rate by light treatment, with 95% confidence interval
germination_by_light <- germination_data %>%
  group_by(light) %>%
  summarize(
    mean     = mean(germination, na.rm = TRUE),
    sd       = sd(germination, na.rm = TRUE),
    n        = n(),
    se       = sd / sqrt(n),
    ci_lower = mean - qt(0.975, df = n - 1) * se,
    ci_upper = mean + qt(0.975, df = n - 1) * se
  )
germination_by_light


# ==============================================================================
# 1. Random-effect structure selection (fixed effects held constant)
# ==============================================================================
# The response is binomial: germinated vs. non-germinated seeds out of 100.

re_site_block_and_year <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block) + (1 | year),
  family = binomial, data = germination_data)

re_site_block <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block),
  family = binomial, data = germination_data)

re_none <- glm(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation),
  family = binomial, data = germination_data)

aic_random_effects <- data.frame(
  random_effects = c("site_block + year", "site_block", "none"),
  AIC = c(AIC(re_site_block_and_year), AIC(re_site_block), AIC(re_none))
)
aic_random_effects


# ==============================================================================
# 2. Fixed-effect selection (random effect: site_block)
# ==============================================================================
# Candidate models, from the most to the least complex.

# 1. All main effects + temperature x precipitation + light x each climate variable
fe_model_1 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(temperature) + light:scale(precipitation) +
    light:scale(nb_late_frost_event) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 2. Without light x frost
fe_model_2 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(temperature) + light:scale(precipitation) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 3. Without light x frost and light x precipitation
fe_model_3 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    light:scale(temperature) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 4. Main effects + temperature x precipitation only
fe_model_4 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    scale(temperature):scale(precipitation) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 5. Main effects only
fe_model_5 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(nb_late_frost_event) + scale(precipitation) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 6. Without frost
fe_model_6 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    scale(precipitation) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 7. Latitude + light + temperature
fe_model_7 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light + scale(temperature) +
    (1 | site_block),
  family = binomial, data = germination_data)

# 8. Latitude + light
fe_model_8 <- glmer(
  cbind(germination, 100 - germination) ~ latitude + light +
    (1 | site_block),
  family = binomial, data = germination_data)

# 9. Latitude only
fe_model_9 <- glmer(
  cbind(germination, 100 - germination) ~ latitude +
    (1 | site_block),
  family = binomial, data = germination_data)

# 10. Null model (intercept only)
fe_model_10 <- glmer(
  cbind(germination, 100 - germination) ~ 1 +
    (1 | site_block),
  family = binomial, data = germination_data)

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
  fe_model_10 = fe_model_10
)

# AICc table used to choose the final model
aictab(candidate_models)

selected_model <- fe_model_1  # model retained from the AICc table above


# ==============================================================================
# 3. Selected model: diagnostics and summary
# ==============================================================================

# Residual diagnostics (SI figure)
source(file.path(dir_code, "diagnostic_plot_function.R"))  # defines diagnostic_plots()

ggsave(plot = diagnostic_plots(selected_model, germination_data),
       filename = file.path(dir_figures, "SI_diag_plot_germ.png"),
       width = 8, height = 10)

summary(selected_model)
car::Anova(selected_model, type = 2)
anova(selected_model)

# Marginal (fixed effects) and conditional (fixed + random effects) R2
r.squaredGLMM(selected_model)


# ==============================================================================
# 4. Figure 3: predicted germination for each climate variable, by light level
# ==============================================================================

prediction_temperature <- ggpredict(selected_model,
                                    terms = c("temperature [all]", "light"),
                                    back_transform = TRUE)
prediction_precipitation <- ggpredict(selected_model,
                                      terms = c("precipitation [all]", "light"),
                                      back_transform = TRUE)
prediction_frost <- ggpredict(selected_model,
                              terms = c("nb_late_frost_event [all]", "light"),
                              back_transform = TRUE)

# Prediction curve with confidence ribbon, one line per light treatment
plot_prediction <- function(prediction, x_label) {
  ggplot(prediction, aes(x = x, y = predicted,
                         color = group, fill = group, linetype = group)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
                alpha = 0.2, color = NA) +
    labs(x        = x_label,
         y        = "Predicted germination probability",
         color    = "Light treatment",
         fill     = "Light treatment",
         linetype = "Light treatment") +
    theme_minimal() +
    coord_cartesian(ylim = c(0, 0.49)) +
    theme(plot.margin  = margin(5.5, 5.5, 5.5, 5.5),
          strip.text.x = element_text(size = 14),
          axis.text    = element_text(size = 14),
          axis.title   = element_text(size = 15),
          legend.title = element_text(size = 16),
          legend.text  = element_text(size = 14),
          legend.position = "bottom") +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0))
}

plot_temperature_effect   <- plot_prediction(prediction_temperature, "Temperature (in °C)")
plot_precipitation_effect <- plot_prediction(prediction_precipitation, "Precipitation (in mm)") +
  ylab(NULL)
plot_frost_effect         <- plot_prediction(prediction_frost, "# late frost events") +
  ylab(NULL)

figure_3 <- ggarrange(plot_temperature_effect,
                      plot_precipitation_effect,
                      plot_frost_effect,
                      nrow = 1, ncol = 3,
                      common.legend = TRUE, legend = "bottom",
                      labels = c("a", "b", "c"),
                      label.x = -0.02,  # panel label offset
                      label.y = 1.02) +
  bgcolor("white") +
  border("white")

ggsave(plot = figure_3,
       filename = file.path(dir_figures, "germination_interaction_effect.png"),
       width = 9, height = 4.5)


# ==============================================================================
# 5. Figure 4: fitted vs. observed germination by site and light level
# ==============================================================================

# Fitted values (percentage scale) include the site_block random effect
germination_data$fitted <- predict(selected_model, newdata = germination_data,
                                   type = "response")

# Mean and SD of fitted values across plots
fitted_by_site <- germination_data %>%
  group_by(site, light) %>%
  summarize(mean = mean(fitted),
            sd   = sd(fitted),
            .groups = "drop") %>%
  rename(`Light level` = light)

# Observed median germination
observed_by_site <- germination_data %>%
  group_by(site, light) %>%
  summarize(median_germination = median(germination),
            .groups = "drop") %>%
  rename(`Light level` = light)

plot_site_effect <- ggplot() +
  geom_rect(data = range_bands,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = Site),
            alpha = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_d() +
  geom_point(data = fitted_by_site,
             aes(x = site, y = mean * 100)) +
  geom_errorbar(data = fitted_by_site,
                aes(x = site, ymin = mean * 100 - sd * 100, ymax = mean * 100 + sd * 100)) +
  geom_point(data = observed_by_site,
             aes(x = site, y = median_germination),
             color = "red", shape = 3, size = 3) +
  facet_wrap(~`Light level`) +
  ylab("Germination (%)") +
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
       filename = file.path(dir_figures, "germination_site_effect.png"),
       width = 8, height = 4)


# ==============================================================================
# 6. SI figure: observed germination by year
# ==============================================================================

germination_by_year <- germination_data %>%
  group_by(year, site, light) %>%
  summarize(mean_germination = mean(germination),
            sd_germination   = sd(germination),
            .groups = "drop")

plot_germination_by_year <- ggplot(
  germination_by_year,
  aes(x = site, y = mean_germination, color = light,
      ymin = mean_germination - sd_germination,
      ymax = mean_germination + sd_germination)
) +
  geom_errorbar(position = position_dodge(width = 0.6), linewidth = 1) +
  facet_wrap(~year) +
  labs(x     = "Site",
       y     = "Observed germination probability",
       color = "Light treatment") +
  theme(strip.text.x = element_text(size = 14),
        axis.text    = element_text(size = 14),
        axis.title   = element_text(size = 15),
        legend.title = element_text(size = 16),
        legend.text  = element_text(size = 14))

ggsave(plot = plot_germination_by_year,
       filename = file.path(dir_figures, "SI_germ_year.png"),
       width = 12, height = 4.5)