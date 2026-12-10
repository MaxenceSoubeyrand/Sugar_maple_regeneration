# ==============================================================================
# Model diagnostic plots
# ------------------------------------------------------------------------------
# diagnostic_plots(model, data, random_effect = NULL)
#
# Builds a 6-panel figure of residual diagnostics for a (generalized) linear
# mixed model:
#   a. Pearson residuals vs. fitted values
#   b. QQ-plot of Pearson residuals
#   c. Pearson residuals by site
#   d. QQ-plot of the random-effect estimates
#   e. QQ-plot of DHARMa simulated residuals (with Kolmogorov-Smirnov test)
#   f. DHARMa residuals vs. rank-transformed model predictions
#
# Arguments:
#   model          a fitted lme4 model (lmer or glmer)
#   data           the data used to fit the model; must contain a `site` column
#                  and have the same rows, in the same order, as the model data
#   random_effect  name of the random effect shown in panel d. By default,
#                  "site" if it exists in the model, otherwise "site_block".
#
# Returns a ggarrange object (can be passed to ggsave()).
#
# Requires: ggplot2 (attached, e.g. via tidyverse), ggpubr, DHARMa, lme4
# ==============================================================================

diagnostic_plots <- function(model, data, random_effect = NULL) {
  
  # ---- Residuals ---------------------------------------------------------------
  diagnostics_df <- data.frame(
    fitted  = fitted(model),
    pearson = resid(model, type = "pearson"),
    site    = data$site
  )
  
  # a. Pearson residuals vs. fitted values
  plot_pearson_fitted <- ggplot(diagnostics_df, aes(fitted, pearson)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(x = "Adjusted probability",
         y = "Pearson residuals",
         title = "Pearson residuals vs fitted values") +
    theme_bw()
  
  # b. QQ-plot of Pearson residuals
  plot_pearson_qq <- ggplot(diagnostics_df, aes(sample = pearson)) +
    stat_qq(alpha = 0.6) +
    stat_qq_line() +
    labs(x = "Theoretical quantiles",
         y = "Pearson residuals",
         title = "Pearson residuals QQ-plot") +
    theme_bw()
  
  # c. Pearson residuals by site
  plot_site_residuals <- ggplot(diagnostics_df, aes(site, pearson)) +
    geom_boxplot(outlier.alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    labs(x = "Site",
         y = "Pearson residuals",
         title = "Site residuals") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90))
  
  # ---- Random effects ----------------------------------------------------------
  # d. QQ-plot of the random-effect estimates
  random_effects_list <- lme4::ranef(model)
  
  if (is.null(random_effect)) {
    random_effect <- intersect(c("site", "site_block"), names(random_effects_list))[1]
    if (is.na(random_effect)) random_effect <- names(random_effects_list)[1]
  }
  random_effect_values <- random_effects_list[[random_effect]][, 1]
  
  plot_random_effect_qq <- ggplot(data.frame(estimate = random_effect_values),
                                  aes(sample = estimate)) +
    stat_qq() +
    stat_qq_line() +
    labs(x = "Theoretical quantiles",
         y = "Pearson residuals",
         title = "Random effect QQ-plots") +
    theme_bw()
  
  # ---- DHARMa simulated residuals ---------------------------------------------
  simulated_residuals <- DHARMa::simulateResiduals(model)
  
  dharma_df <- data.frame(
    residual   = simulated_residuals$scaledResiduals,
    prediction = simulated_residuals$fittedPredictedResponse
  )
  
  # e. QQ-plot against the uniform distribution
  dharma_qq_df <- data.frame(
    expected = sort(ppoints(length(dharma_df$residual))),
    observed = sort(dharma_df$residual)
  )
  
  ks_p_value <- ks.test(dharma_df$residual, "punif")$p.value
  
  plot_dharma_qq <- ggplot(dharma_qq_df, aes(expected, observed)) +
    geom_point(size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
    labs(title = "DHARMa QQ plot residuals",
         x = "Uniform quantiles",
         y = "DHARMa simulates residuals") +
    theme_classic() +
    annotate("text", x = 0.1, y = 0.8,
             label = paste0("KS test: p = ", round(ks_p_value, 3)),
             hjust = 0)
  
  # f. Residuals vs. predictions (dashed lines: 0.25, 0.5 and 0.75 quantiles)
  plot_dharma_residuals <- ggplot(dharma_df, aes(prediction, residual)) +
    geom_point(shape = 1) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
    geom_hline(yintercept = 0.25, linetype = 2) +
    geom_hline(yintercept = 0.5,  linetype = 2) +
    geom_hline(yintercept = 0.75, linetype = 2) +
    labs(title = "DHARMa residual vs. predicted",
         x = "Model predictions (rank transformed)",
         y = "DHARMa residual") +
    theme_classic()
  
  # ---- Assemble ----------------------------------------------------------------
  ggpubr::ggarrange(
    plotlist = list(plot_pearson_fitted, plot_pearson_qq, plot_site_residuals,
                    plot_random_effect_qq, plot_dharma_qq, plot_dharma_residuals),
    ncol = 2, nrow = 3,
    labels = c("a", "b", "c", "d", "e")
  )
}
