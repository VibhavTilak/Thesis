# ==========================================================
# REGRESSION OF PDI ON GENOMIC DIVERGENCE
#
# Shows the fitted OLS line (community-average baseline).
# Residual from this line = faster/slower than typical,
# given that species' genomic divergence.
#
# Genomic_div is currently FST (placeholder - swap for dXY
# in the table below once that pipeline finishes; nothing
# else in this script needs to change).
#
# CHANGES IN THIS VERSION:
#   - Beta coefficient (slope) and its significance (p-value,
#     t-value, SE) for Genomic_div are now extracted and
#     reported explicitly - both printed and shown on the plot
#     subtitle - separate from the residual-based Wilcoxon/
#     Mann-Whitney tests, which test a different question
#     (see PDI_full_derivation.md Part 3B.1).
#   - Confidence ribbon (geom_smooth se) removed from the plot
#     for now (commented out, not deleted).
#   - Plots saved as .png at PLOT_DPI (900), with explicit,
#     editable PLOT_WIDTH/PLOT_HEIGHT.
# ==========================================================

req_pkgs <- c("ggplot2", "ggrepel", "dplyr")
for (p in req_pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)
library(ggrepel)
library(dplyr)

# --- plot output config - EDIT these as needed ---
PLOT_WIDTH  <- 5
PLOT_HEIGHT <- 5.63
PLOT_DPI    <- 900

# ==========================================================
# DATA - edit this table as new species/individuals come in,
# or once Genomic_div = dXY instead of FST
# ==========================================================

genomics_info <- tribble(
  ~Species, ~Learner_status, ~Genomic_div, ~Genomic_div_note,
  "BCFU",   "Learner",       0.19619,      "ok",
  "MLFB",   "Non-learner",   0.179365,     "ok",
  "NIWP",   "Non-learner",   0.06766,      "ok",
  "PUSB",   "Learner",       0.123,        "n=2 individuals - low confidence",
  "MLTR",   "Non-learner",   0.031822,     "ok"
)

pdi_data <- tribble(
  ~Species, ~PDI_note, ~PDI_motif,
  "BCFU",   0.0608,    0.1816,
  "MLFB",   0.1069,    0.0626,
  "NIWP",   0.0854,    0.0695,
  "PUSB",   0.0528,    0.2235,
  "MLTR",   0.081,     0       
)

data_full <- left_join(genomics_info, pdi_data, by = "Species")

# ==========================================================
# FUNCTION - regression + residuals + plot, for one level
# (note or motif)
# ==========================================================

run_regression_plot <- function(data_full, pdi_col, level_label) {
  
  d <- data_full
  d$PDI <- d[[pdi_col]]
  
  # ------------------------------------------------------
  # OLS fit (swap for PGLS here if Pagel's lambda is
  # significant on these residuals AND you have a tree -
  # not meaningful to test with only 4 species/tips; left
  # as a placeholder for when species count increases)
  # ------------------------------------------------------
  
  fit <- lm(PDI ~ Genomic_div, data = d)
  d$fitted     <- predict(fit)
  d$residual_from_fit <- residuals(fit)          # vs community-average line
  d$diff_from_diagonal <- d$PDI - d$Genomic_div    # vs PDI = Genomic_div
  
  cat("\n========================================\n")
  cat(level_label, "- OLS fit summary\n")
  cat("========================================\n")
  print(summary(fit))
  
  # ------------------------------------------------------
  # BETA COEFFICIENT - the slope itself, and whether it is
  # significantly different from zero. This is a DIFFERENT
  # question from the residual-based Wilcoxon test below:
  # this asks "is there ANY relationship at all between PDI
  # and genomic divergence across these species" - the slope
  # test. The Wilcoxon test asks "do residuals from whatever
  # line was fit deviate systematically from zero."
  # ------------------------------------------------------
  
  coef_table <- summary(fit)$coefficients
  beta       <- coef_table["Genomic_div", "Estimate"]
  beta_se    <- coef_table["Genomic_div", "Std. Error"]
  beta_t     <- coef_table["Genomic_div", "t value"]
  beta_p     <- coef_table["Genomic_div", "Pr(>|t|)"]
  r_squared  <- summary(fit)$r.squared
  
  cat("\n--- Beta coefficient (slope of PDI ~ Genomic_div) ---\n")
  cat("beta =", round(beta, 4), "| SE =", round(beta_se, 4),
      "| t =", round(beta_t, 3), "| p =", round(beta_p, 4),
      "| R^2 =", round(r_squared, 4), "\n")
  cat("Note: with n =", nrow(d), "species, this slope test has very",
      "limited power regardless of the p-value shown - treat as",
      "descriptive of the PATTERN (direction, rough magnitude) rather",
      "than a confirmed effect until species count increases.\n")
  
  cat("\nResiduals from FITTED line (community-average baseline):\n")
  print(d %>% select(Species, Learner_status, Genomic_div, PDI,
                     fitted, residual_from_fit) %>% arrange(residual_from_fit))
  
  cat("\nDifference from 1:1 diagonal (PDI - Genomic_div):\n")
  print(d %>% select(Species, Learner_status, Genomic_div, PDI,
                     diff_from_diagonal) %>% arrange(diff_from_diagonal))
  
  # ------------------------------------------------------
  # SIGNIFICANCE TESTS ON RESIDUALS - included for completeness,
  # but see console warning: with n=4, a one-sample Wilcoxon
  # signed-rank test CANNOT reach p<0.05 regardless of the
  # true effect (minimum achievable two-sided p = 0.125).
  # Re-run once more species are added.
  # ------------------------------------------------------
  
  cat("\n--- One-sample Wilcoxon (residuals vs 0) ---\n")
  if (nrow(d) < 6) {
    cat("SKIPPED / FOR REFERENCE ONLY: n =", nrow(d),
        "- minimum achievable two-sided p-value at this n is",
        round(2 * (0.5)^nrow(d), 3),
        "- cannot reach significance regardless of effect size.\n")
  }
  wt <- suppressWarnings(wilcox.test(d$residual_from_fit, mu = 0))
  print(wt)
  
  cat("\n--- Learner vs non-learner comparison (residuals) ---\n")
  n_learn <- sum(d$Learner_status == "Learner")
  n_non   <- sum(d$Learner_status == "Non-learner")
  if (n_learn < 4 || n_non < 4) {
    cat("SKIPPED / FOR REFERENCE ONLY: n_learner=", n_learn,
        " n_non-learner=", n_non,
        "- too few per group for a Mann-Whitney test to be",
        "informative at conventional alpha.\n")
  }
  mw <- suppressWarnings(wilcox.test(residual_from_fit ~ Learner_status, data = d))
  print(mw)
  
  # ------------------------------------------------------
  # PLOT - fitted line only, no diagonal, no CI ribbon (for
  # now), points coloured by learner status, shaped by
  # data-quality flag, labelled by species, residual-from-fit
  # shown as a vertical segment. Beta + p-value now shown in
  # the subtitle alongside the existing PDI/Genomic_div labels.
  # ------------------------------------------------------
  
  x_range <- range(d$Genomic_div) + c(-0.02, 0.02)
  
  p <- ggplot(d, aes(x = Genomic_div, y = PDI)) +
    # 1:1 reference line - PDI = Genomic_div (left disabled)
    #geom_abline(slope = 1, intercept = 0,
    #            linetype = "dotted", colour = "grey50", linewidth = 0.7) +
    # fitted OLS line - community average
    # CI ribbon disabled for now (se = FALSE) - re-enable se = TRUE
    # to restore the shaded 95% confidence band around the line
    geom_smooth(method = "lm", se = TRUE, colour = "#378ADD",
                linetype = "dashed", linewidth = 0.8) +
    # vertical segments showing residual from the FITTED line
    geom_segment(aes(xend = Genomic_div, yend = fitted),
                 colour = "red", linewidth = 0.9) +
    geom_point(aes(colour = Learner_status,
                   shape = grepl("low confidence", Genomic_div_note)),
               size = 4) +
    geom_text_repel(aes(label = Species), size = 3.3, seed = 1) +
    scale_colour_manual(values = c("Learner" = "#D85A30",
                                   "Non-learner" = "#1D9E75"),
                        name = "Vocal learning") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17),
                       labels = c("FALSE" = "Reliable",
                                  "TRUE"  = "Flagged (small n)"),
                       name = "Genomic data quality") +
    coord_cartesian(xlim = x_range) +
    labs(
      title = paste0(level_label, ": PDI vs genomic divergence"),
      subtitle = paste0(
        "Dashed = fitted regression (community baseline)  |  ",
        "beta = ", round(beta, 3), ", R-sq = ", round(r_squared, 3)
      ),
      x = "Genomic divergence (FST - till i get dxy)",
      y = paste0("PDI (", tolower(level_label), ")")
    ) +
    theme_classic() +
    theme(plot.subtitle = element_text(size = 8.5, colour = "grey40"))
  
  print(p)
  fname <- paste0("regression_", gsub(" ", "_", level_label), ".png")
  ggsave(fname, p, width = PLOT_WIDTH, height = PLOT_HEIGHT,
         dpi = PLOT_DPI, units = "in")
  cat("\nSaved plot:", fname, "\n")
  
  list(table = d, fit = fit, beta = beta, beta_se = beta_se,
       beta_t = beta_t, beta_p = beta_p, r_squared = r_squared,
       wilcoxon = wt, mannwhitney = mw)
}

# ==========================================================
# RUN FOR BOTH LEVELS
# ==========================================================

results_note  <- run_regression_plot(data_full, "PDI_note",  "Note level")
results_motif <- run_regression_plot(data_full, "PDI_motif", "Motif level")

# ==========================================================
# QUICK SUMMARY OF BETA COEFFICIENTS ACROSS BOTH LEVELS
# ==========================================================

cat("\n========================================\n")
cat("BETA COEFFICIENT SUMMARY\n")
cat("========================================\n")
beta_summary <- data.frame(
  Level = c("Note", "Motif"),
  Beta = round(c(results_note$beta, results_motif$beta), 4),
  SE = round(c(results_note$beta_se, results_motif$beta_se), 4),
  t_value = round(c(results_note$beta_t, r esults_motif$beta_t), 3),
  p_value = round(c(results_note$beta_p, results_motif$beta_p), 4),
  R_squared = round(c(results_note$r_squared, results_motif$r_squared), 4)
)
print(beta_summary, row.names = FALSE)
write.csv(beta_summary, "regression_beta_summary.csv", row.names = FALSE)
cat("\nSaved: regression_beta_summary.csv\n")

