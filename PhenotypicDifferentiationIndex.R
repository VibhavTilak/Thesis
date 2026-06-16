# ==========================================================
# PALGHAT GAP ACOUSTIC DIFFERENTIATION ANALYSIS
# PDI (Phenotypic Differentiation Index) FRAMEWORK
# Note level AND Motif level
# Version 2 — row names error fixed
# ==========================================================

library(tidyverse)
library(vegan)
library(caret)
library(ggplot2)

# ==========================================================
# FUNCTION — FULL PIPELINE PER LEVEL
# ==========================================================

run_analysis <- function(filepath, level_name, species_name) {
  
  cat("\n", rep("=", 60), "\n")
  cat("SPECIES:", species_name, "| LEVEL:", level_name, "\n")
  cat(rep("=", 60), "\n")
  
  # --------------------------------------------------------
  # READ DATA
  # --------------------------------------------------------
  
  dat <- read.csv(filepath, check.names = FALSE)
  
  cat("\nRaw rows:", nrow(dat), "\n")
  
  # --------------------------------------------------------
  # FILTER LOW QUALITY
  # --------------------------------------------------------
  
  dat <- dat %>%
    filter(`SNR NIST Quick (dB)` >= 10)
  
  cat("Rows after SNR filter:", nrow(dat), "\n")
  
  # --------------------------------------------------------
  # CHECK REGION DISTRIBUTION
  # --------------------------------------------------------
  
  cat("\nRegion distribution:\n")
  print(table(dat$Region))
  
  # --------------------------------------------------------
  # REMOVE NON-ACOUSTIC COLUMNS
  # --------------------------------------------------------
  
  drop_cols <- c(
    "Selection", "View", "Channel",
    "Begin File", "Begin Path",
    "Begin Time (s)", "End Time (s)",
    "Center Time Rel.", "Center Time (s)",
    "LABEL", "Peak Freq Contour (Hz)",
    "PFC Slope (Hz/ms)"
  )
  
  drop_cols_present <- intersect(drop_cols, colnames(dat))
  metadata <- data.frame(Region = dat$Region)
  acoustic <- dat %>%
    select(-all_of(drop_cols_present), -Region)
  
  # --------------------------------------------------------
  # COMPLETE CASES
  # --------------------------------------------------------
  
  keep <- complete.cases(acoustic)
  acoustic <- acoustic[keep, ]
  metadata <- metadata[keep, , drop = FALSE]
  
  # --------------------------------------------------------
  # FORCE NUMERIC
  # --------------------------------------------------------
  
  acoustic <- acoustic %>%
    mutate(across(everything(), as.numeric))
  
  # --------------------------------------------------------
  # REMOVE ZERO VARIANCE COLUMNS
  # --------------------------------------------------------
  
  zero_var <- apply(acoustic, 2, var, na.rm = TRUE) == 0
  if(any(zero_var)) {
    acoustic <- acoustic[, !zero_var]
  }
  
  # --------------------------------------------------------
  # REMOVE HIGHLY CORRELATED VARIABLES (r > 0.9)
  # --------------------------------------------------------
  
  cor_mat <- cor(acoustic, use = "complete.obs")
  high_cor <- findCorrelation(cor_mat, cutoff = 0.9)
  
  if(length(high_cor) > 0) {
    cat("\nVariables removed (r > 0.9):",
        colnames(acoustic)[high_cor], "\n")
    acoustic <- acoustic[, -high_cor]
  }
  
  cat("Variables retained:", ncol(acoustic), "\n")
  
  # --------------------------------------------------------
  # SCALE
  # --------------------------------------------------------
  
  X <- scale(acoustic)
  
  # --------------------------------------------------------
  # PCA
  # --------------------------------------------------------
  
  pca <- prcomp(X, scale. = FALSE)
  cumvar <- cumsum(pca$sdev^2 / sum(pca$sdev^2))
  npcs <- which(cumvar >= 0.80)[1]
  
  cat("\nPCs retained (80% variance):", npcs, "\n")
  cat("Cumulative variance:", round(cumvar[npcs] * 100, 1), "%\n")
  
  cat("\nTop loadings PC1:\n")
  print(round(sort(abs(pca$rotation[,1]),
                   decreasing=TRUE)[1:5], 3))
  
  cat("\nTop loadings PC2:\n")
  print(round(sort(abs(pca$rotation[,2]),
                   decreasing=TRUE)[1:5], 3))
  
  pcs <- as.data.frame(pca$x[, 1:npcs])
  pcs_df <- cbind(metadata, pcs)
  
  # --------------------------------------------------------
  # PERMANOVA — PDI
  # --------------------------------------------------------
  
  perm <- adonis2(
    pcs ~ Region,
    data = pcs_df,
    method = "euclidean",
    permutations = 999
  )
  
  cat("\nPERMANOVA:\n")
  print(perm)
  
  PDI  <- perm$R2[1]
  pval <- perm$`Pr(>F)`[1]
  
  cat("\nPDI =", round(PDI, 4), "| p =", round(pval, 4), "\n")
  
  # --------------------------------------------------------
  # DISPERSION — individual variation
  # --------------------------------------------------------
  
  dist_mat  <- dist(pcs, method = "euclidean")
  bd        <- betadisper(dist_mat, metadata$Region)
  disp_test <- permutest(bd, permutations = 999)
  
  cat("\nDispersion test:\n")
  print(disp_test$tab)
  
  disp <- tapply(bd$distances, metadata$Region, mean)
  
  cat("\nMean distance to centroid:\n")
  for(r in names(disp)) cat(" ", r, ":", round(disp[r], 4), "\n")
  
  # FIX — use as.numeric to strip row names
  npg_disp <- as.numeric(disp["NPG"])
  spg_disp <- as.numeric(disp["SPG"])
  disp_ratio <- npg_disp / spg_disp
  disp_pval  <- as.numeric(disp_test$tab$`Pr(>F)`[1])
  
  cat("\nDispersion ratio (NPG/SPG) =", round(disp_ratio, 4), "\n")
  if(disp_ratio > 1) cat("→ NPG more variable\n")
  if(disp_ratio < 1) cat("→ SPG more variable\n")
  
  # --------------------------------------------------------
  # PCA PLOT
  # --------------------------------------------------------
  
  var_pc1 <- round(pca$sdev[1]^2 / sum(pca$sdev^2) * 100, 1)
  var_pc2 <- round(pca$sdev[2]^2 / sum(pca$sdev^2) * 100, 1)
  
  plot_df <- data.frame(
    PC1    = pca$x[, 1],
    PC2    = pca$x[, 2],
    Region = metadata$Region
  )
  
  p <- ggplot(plot_df, aes(PC1, PC2, colour = Region)) +
    geom_point(alpha = 0.7, size = 2.5) +
    stat_ellipse(linewidth = 1, level = 0.95) +
    labs(
      title    = paste(species_name, "|", level_name),
      subtitle = paste0(
        "PDI = ", round(PDI, 3),
        "  |  p = ", round(pval, 3),
        "  |  Dispersion ratio (NPG/SPG) = ",
        round(disp_ratio, 3)
      ),
      x = paste0("PC1 (", var_pc1, "%)"),
      y = paste0("PC2 (", var_pc2, "%)")
    ) +
    scale_colour_manual(
      values = c("NPG" = "#1D9E75", "SPG" = "#D85A30")
    ) +
    theme_classic() +
    theme(plot.subtitle = element_text(size = 9,
                                       colour = "grey40"))
  
  print(p)
  
  fname <- paste0(species_name, "_",
                  gsub(" ", "_", level_name), "_PCA.pdf")
  ggsave(fname, p, width = 7, height = 5)
  cat("Plot saved:", fname, "\n")
  
  # --------------------------------------------------------
  # RETURN RESULTS — clean, no row names
  # --------------------------------------------------------
  
  data.frame(
    Species           = species_name,
    Level             = level_name,
    N_NPG             = as.integer(sum(metadata$Region == "NPG")),
    N_SPG             = as.integer(sum(metadata$Region == "SPG")),
    Variables_used    = as.integer(ncol(acoustic)),
    PCs_retained      = as.integer(npcs),
    PDI               = round(PDI, 4),
    PDI_pvalue        = round(pval, 4),
    NPG_dispersion    = round(npg_disp, 4),
    SPG_dispersion    = round(spg_disp, 4),
    Dispersion_ratio  = round(disp_ratio, 4),
    Dispersion_pvalue = round(disp_pval, 4),
    stringsAsFactors  = FALSE
  )
}

# ==========================================================
# RUN ANALYSES
# Change filenames and species names as needed
# ==========================================================

results_BCFU_note <- run_analysis(
  filepath     = "Vibhav_thesis_acoustics - BCFU_notelvl.csv",
  level_name   = "Note level",
  species_name = "BCFU"
)

results_BCFU_motif <- run_analysis(
  filepath     = "Vibhav_thesis_acoustics - BCFU_motiflvl.csv",
  level_name   = "Motif level",
  species_name = "BCFU"
)

results_PUSB_note <- run_analysis(
  filepath     = "Vibhav_thesis_acoustics - PUSB_notelvl.csv",
  level_name   = "Note level",
  species_name = "PUSB"
)

results_PUSB_motif <- run_analysis(
  filepath     = "Vibhav_thesis_acoustics - PUSB_motiflvl.csv",
  level_name   = "Motif level",
  species_name = "PUSB"
)

# ==========================================================
# COMBINE AND SAVE ALL RESULTS
# ==========================================================

all_results <- rbind(
  results_BCFU_note,
  results_BCFU_motif,
  results_PUSB_note,
  results_PUSB_motif
)

cat("\n", rep("=", 60), "\n")
cat("FULL RESULTS SUMMARY\n")
cat(rep("=", 60), "\n")
print(all_results)

write.csv(all_results, "all_species_results.csv",
          row.names = FALSE)

cat("\nSaved: all_species_results.csv\n")
