# ==============================================================================
# Sugar maple seedling mortality and frost injury: models and Figure 5
# ------------------------------------------------------------------------------
# Models the combined probability of mortality and frost (cold) injury of
# seedlings (binomial GLMM) as a function of latitude, light treatment and
# climate (temperature, precipitation, number of late frost events), then
# produces:
#   - Figure 5 : (a) observed mortality + frost injury by site and year,
#                (b-d) model predictions for each climate variable
#   - SI       : model diagnostics
#
# Workflow:
#   1. Build the seedling status table (alive / cold injury / dead)
#   2. Keep at most one event per seedling and join the climate variables
#   3. Select the random-effect structure (AIC), then the fixed effects (AICc)
#   4. Inspect the selected model and plot its predictions
#
# Inputs:
#   data/height.xlsx           seedling records (columns "HT 2005" to "HT 2007")
#   data/clim_growth.rds       climate variables (see climate_figure2_figS1.R)
#   code/diagonistic_plot_function.R   defines diagnostic_plots()
# Outputs (in figures/):
#   SI_diag_plot_mortality.png, frost_dead_plot.png
# ==============================================================================

rm(list = ls())

library(tidyverse)
library(readxl)     # read_excel()
library(lme4)       # glmer()
library(AICcmodavg) # aictab()
library(MuMIn)      # r.squaredGLMM()
library(binom)      # binom.confint()
library(ggeffects)  # ggpredict()
library(ggpubr)     # ggarrange()
# The car package is also required (car::Anova); it is not attached on purpose,
# to avoid masking dplyr functions.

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

# Number of seedlings per site, used as the denominator in Figure 5a (hard-coded)
seedlings_per_site <- 360


# ==============================================================================
# 1. Seedling status table
# ==============================================================================
# Codes in the field data: "c" = cold injury, "d" and "m" = dead.
# Any other value (a height, or a missing value) is treated as alive.
# 2005 is removed because there was no mortality at transplantation.

height_raw <- read_excel(file.path(dir_data, "height.xlsx"))

seedling_status <- height_raw %>%
  pivot_longer(cols = c(`HT 2005`, `HT 2006`, `HT 2007`),
               names_to = "year", values_to = "height_record") %>%
  mutate(year   = gsub("HT ", "", year),
         status = case_when(height_record == "c"             ~ "cold injury",
                            height_record %in% c("d", "m")   ~ "dead",
                            .default = "alive")) %>%
  select(site, seedling_ID, light, block, year, status) %>%
  filter(year != "2005")


# ==============================================================================
# 2. Figure 5a: observed mortality and frost injury by site and year
# ==============================================================================
# Cold injury and mortality are combined (both count as an event).

events_per_site_year <- seedling_status %>%
  filter(status != "alive") %>%
  group_by(site, year) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(site = factor(site, levels = site_order))

plot_status <- ggplot(events_per_site_year,
                      aes(x = year, y = n / seedlings_per_site)) +
  geom_col(fill = "black") +
  facet_wrap(~site, ncol = 5) +
  labs(x = "Year", y = "Combined probability of\nmortality and frost injury") +
  theme_minimal() +
  theme(strip.text.x = element_text(size = 12),
        axis.text    = element_text(size = 12),
        axis.title   = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text  = element_text(size = 12),
        legend.position  = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA))


# ==============================================================================
# 3. Model data: one event per seedling, climate and latitude
# ==============================================================================

# Binary response: 1 = cold injury or dead, 0 = alive.
# Rows are dropped once a seedling has had a second event (e.g. cold injury
# followed by death), so that each seedling contributes at most one event.
mortality_data <- seedling_status %>%
  mutate(dead_or_injured = as.integer(status != "alive"),
         light = factor(unname(light_labels[light]),
                        levels = c("Dense-canopy", "Intermediate", "Open-canopy"))) %>%
  group_by(site, seedling_ID, light, block) %>%
  mutate(cumulative_events = cumsum(dead_or_injured)) %>%
  filter(cumulative_events <= 1) %>%
  ungroup() %>%
  select(-cumulative_events)

# Proportion of events by light treatment, with exact 90% confidence intervals
mortality_by_light <- mortality_data %>%
  group_by(light) %>%
  summarise(n_obs       = n(),
            n_events    = sum(dead_or_injured == 1),
            prop_events = mean(dead_or_injured == 1)) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(ci = list(binom.confint(n_events, n_obs, conf.level = 0.90, methods = "exact"))) %>%
  unnest(ci, names_sep = "_")

mortality_by_light

# Climate (growth-season) variables and site latitude
climate_growth <- readRDS(file.path(dir_data, "clim_growth.rds")) %>%
  mutate(year = as.character(year)) %>%
  rename(nb_late_frost_event = n_frost)

mortality_data <- mortality_data %>%
  left_join(climate_growth, by = join_by(site, year)) %>%
  left_join(select(site_coordinates, site, latitude), by = "site") %>%
  mutate(site = factor(site, levels = site_order))


# ==============================================================================
# 4. Random-effect structure selection (fixed effects held constant)
# ==============================================================================
# `site/block` = site + block nested within site.

re_site_block_seedling_year <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    (1 | site/block) + (1 | seedling_ID) + (1 | year),
  data = mortality_data, family = binomial)

re_site_block_seedling <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    (1 | site/block) + (1 | seedling_ID),
  data = mortality_data, family = binomial)

re_site_block <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    (1 | site/block),
  data = mortality_data, family = binomial)

re_none <- glm(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event),
  data = mortality_data, family = binomial)

aic_random_effects <- data.frame(
  random_effects = c("site/block + seedling_ID + year", "site/block + seedling_ID",
                     "site/block", "none"),
  AIC = c(AIC(re_site_block_seedling_year), AIC(re_site_block_seedling),
          AIC(re_site_block), AIC(re_none))
)
aic_random_effects


# ==============================================================================
# 5. Fixed-effect selection (random effect: site/block)
# ==============================================================================
# Candidate models, from the most to the least complex.

# 1. All main effects + temperature x precipitation + light x each climate variable
fe_model_1 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    light:scale(temperature) + light:scale(precipitation) +
    light:scale(nb_late_frost_event) +
    scale(temperature):scale(precipitation) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 2. Without light x frost
fe_model_2 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    light:scale(temperature) + light:scale(precipitation) +
    scale(temperature):scale(precipitation) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 3. Light x temperature + temperature x precipitation
fe_model_3 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    light:scale(temperature) +
    scale(temperature):scale(precipitation) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 4. Main effects + temperature x precipitation
fe_model_4 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    scale(temperature):scale(precipitation) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 5. Main effects only
fe_model_5 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) + scale(nb_late_frost_event) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 6. Without frost
fe_model_6 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) + scale(precipitation) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 7. Latitude + light + temperature
fe_model_7 <- glmer(
  dead_or_injured ~ latitude + light +
    scale(temperature) +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 8. Latitude + light
fe_model_8 <- glmer(
  dead_or_injured ~ latitude + light +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 9. Latitude only
fe_model_9 <- glmer(
  dead_or_injured ~ latitude +
    (1 | site/block),
  data = mortality_data, family = binomial)

# 10. Null model (intercept only)
fe_model_10 <- glmer(
  dead_or_injured ~ 1 +
    (1 | site/block),
  data = mortality_data, family = binomial)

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

# Model 2 gives a convergence warning, but it is very close to the tolerance
# threshold, so the model is retained.
selected_model <- fe_model_2


# ==============================================================================
# 6. Selected model: diagnostics, summary, R2
# ==============================================================================

# Residual diagnostics (SI figure)
source(file.path(dir_code, "diagonistic_plot_function.R"))  # defines diagnostic_plots()

diagnostic_figure <- diagnostic_plots(selected_model, mortality_data)
diagnostic_figure

ggsave(plot = diagnostic_figure,
       filename = file.path(dir_figures, "SI_diag_plot_mortality.png"),
       width = 8, height = 10)

summary(selected_model)
car::Anova(selected_model, type = 2)

# Marginal (fixed effects) and conditional (fixed + random effects) R2
r2 <- r.squaredGLMM(selected_model)
r2


# ==============================================================================
# 7. Figure 5b-d: predicted probability for each climate variable
# ==============================================================================

# Prediction curve with confidence ribbon.
# grouped = TRUE draws one curve per light treatment.
plot_prediction <- function(prediction, x_label, y_label = NULL, grouped = FALSE,
                            y_limits = NULL) {
  mapping <- if (grouped) {
    aes(x = x, y = predicted, color = group, fill = group, linetype = group)
  } else {
    aes(x = x, y = predicted)
  }
  
  p <- ggplot(prediction, mapping) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
    labs(x = x_label, y = y_label) +
    theme_minimal() +
    theme(strip.text.x = element_text(size = 12),
          axis.text    = element_text(size = 12),
          axis.title   = element_text(size = 14),
          legend.title = element_text(size = 14),
          legend.text  = element_text(size = 12),
          legend.position  = "bottom",
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA))
  
  if (grouped) {
    p <- p + labs(color = "Light treatment", fill = "Light treatment",
                  linetype = "Light treatment")
  }
  if (!is.null(y_limits)) {
    p <- p + ylim(y_limits)
  }
  p
}

# Figure 5b: temperature (one curve; light not shown)
prediction_temperature <- ggpredict(selected_model, terms = "temperature [all]")
plot_temperature_effect <- plot_prediction(
  prediction_temperature,
  x_label  = "Temperature (in °C)",
  y_label  = "Combined probability of\nmortality and frost injury",
  y_limits = c(0, 1))

# Figure 5c: precipitation x light
prediction_precipitation <- ggpredict(selected_model, terms = c("precipitation [all]", "light"))
plot_precipitation_effect <- plot_prediction(
  prediction_precipitation,
  x_label = "Precipitation (in mm)",
  grouped = TRUE)

# Figure 5d: late frost events (one curve; light not shown)
prediction_frost <- ggpredict(selected_model, terms = "nb_late_frost_event [all]")
plot_frost_effect <- plot_prediction(
  prediction_frost,
  x_label = "# late frost events")

# Panels b-d share one legend (light treatment)
figure_5_bcd <- ggarrange(
  plot_temperature_effect, plot_precipitation_effect, plot_frost_effect,
  nrow = 1, ncol = 3,
  common.legend = TRUE, legend = "bottom",
  labels = c("b", "c", "d"),
  label.x = 0.1, label.y = 1.05,
  widths = c(1.20, 1, 1))

figure_5 <- ggarrange(
  ggarrange(plot_status, labels = "a", label.x = 0.04),
  figure_5_bcd,
  nrow = 2, ncol = 1,
  heights = c(0.8, 1)) +
  bgcolor("white") +
  border("white")

ggsave(plot = figure_5,
       filename = file.path(dir_figures, "frost_dead_plot.png"),
       width = 8, height = 6.2)
