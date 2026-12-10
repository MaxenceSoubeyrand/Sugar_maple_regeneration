# ==============================================================================
# Long-term temperature (1980-2018) and experimental period
# ------------------------------------------------------------------------------
# Plots the mean temperature over time for two seasons (Figure S1):
#   - May-June  : germination experiment
#   - May-August: growth experiment
# The grey band marks the experimental period (2005-2007).
# Only years with complete May-August data are kept.
#
# Input (in data/):
#   monthly climate data 1980-2018.csv   monthly mean temperature (";" separated)
# Output (in figures/):
#   Temperature_1980-2018.png
# ==============================================================================

rm(list = ls())

library(tidyverse)

theme_set(theme_bw())


# ---- Settings ----------------------------------------------------------------

dir_data    <- here::here("data")
dir_figures <- here::here("figures")
dir.create(dir_figures, showWarnings = FALSE, recursive = TRUE)

experiment_years <- c(2005, 2007)  # first and last year of the experiments

period_labels <- c(germination = "Germination experiment",
                   growth      = "Growth experiment")
period_colors <- c("Germination experiment" = "#F8766D",
                   "Growth experiment"      = "#00BFC4")


# ---- Load data ---------------------------------------------------------------

climate_monthly <- read.csv(file.path(dir_data, "monthly_climate_1980-2018.csv"), sep = ";") %>%
  rename(year = Year, month = Month, mean_temp = Mean.Temp...C.)


# ---- Seasonal mean temperature -----------------------------------------------
# Keep only years with all four months (May-August) and no missing temperature.

seasonal_temperature <- climate_monthly %>%
  group_by(year) %>%
  filter(all(5:8 %in% month),
         !any(is.na(mean_temp[month %in% 5:8]))) %>%
  summarise(germination = mean(mean_temp[month %in% 5:6]),  # May-June
            growth      = mean(mean_temp[month %in% 5:8]),  # May-August
            .groups = "drop") %>%
  pivot_longer(cols = c(germination, growth),
               names_to = "period", values_to = "mean_temp") %>%
  mutate(period = unname(period_labels[period]))


# ---- Plot --------------------------------------------------------------------

temperature_plot <- ggplot(seasonal_temperature,
                           aes(x = year, y = mean_temp, colour = period)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  # Experimental period
  annotate("rect",
           xmin = experiment_years[1] - 0.5, xmax = experiment_years[2] + 0.5,
           ymin = -Inf, ymax = Inf,
           fill = "grey80", alpha = 0.3, colour = "black") +
  annotate("text",
           x = mean(experiment_years),
           y = min(seasonal_temperature$mean_temp) + 1,
           label = "Experimental\nperiod",
           size = 3) +
  scale_colour_manual(name = "Period", values = period_colors) +
  scale_x_continuous(
    breaks = seq(floor(min(seasonal_temperature$year) / 5) * 5,
                 ceiling(max(seasonal_temperature$year) / 5) * 5,
                 by = 5)) +
  labs(x = "Year", y = "Mean temperature (°C)") +
  theme(panel.grid.major = element_line(colour = "grey85", linewidth = 0.3),
        panel.grid.minor = element_line(colour = "grey92", linewidth = 0.2),
        panel.border     = element_rect(colour = "black", fill = NA),
        legend.position  = "bottom",
        legend.direction = "horizontal",
        legend.title     = element_text(size = 14),
        legend.text      = element_text(size = 12),
        axis.text        = element_text(size = 12),
        axis.title       = element_text(size = 14))

ggsave(plot = temperature_plot,
       filename = file.path(dir_figures, "Temperature_1980-2018.png"),
       width = 10, height = 4, units = "in", dpi = 1000)