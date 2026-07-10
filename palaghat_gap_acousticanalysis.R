# ==========================================================
# PALGHAT GAP ACOUSTIC DIFFERENTIATION ANALYSIS
# PDI (Phenotypic Differentiation Index) FRAMEWORK
# v3 — FINAL (note-level unit, fixed master variable list)
#
# UNIT OF ANALYSIS: note/motif pooled at population level.
# Individual identity is not used — the population's full
# acoustic cloud (all notes from all birds in a region) is
# the comparison unit, following Freeman & Montgomery (2017).
# Notes from the same bird are correlated but this is the
# standard approach in bioacoustic population comparisons;
# acknowledged as a limitation in methods.
#
# LOCKED-IN DECISIONS (see PDI_full_derivation.md):
#   - Fixed master variable list, built once across all
#     species/levels pooled (Part 1C, CORR_CUTOFF = 0.9)
#   - Full-dimensional PERMANOVA on z-scored variables is
#     the PRIMARY inferential statistic (Part 1D.7) —
#     PCA is NOT in the inferential path
#   - NMDS is PRIMARY visualization (on same distance
#     matrix as PERMANOVA)
#   - PCA is SECONDARY visualization only
#   - Both plots saved as .png
# ==========================================================

library(tidyverse)
library(vegan)
library(caret)
library(ggplot2)

# ==========================================================
# PLOT CONFIG — edit these three lines only
# ==========================================================
PLOT_WIDTH  <- 10     # inches
PLOT_HEIGHT <- 5.63     # inches
PLOT_DPI    <- 900
NMDS_TRYMAX <- 100     # random starts for metaMDS

# ==========================================================
# ANALYSIS CONFIG
# ==========================================================
CORR_CUTOFF <- 0.9
N_BOOT      <- 500

file_registry <- tribble(
  ~species, ~level,        ~filepath,
  "BCFU",   "Note level",  "Vibhav_thesis_acoustics - BCFU_notelvl.csv",
  "BCFU",   "Motif level", "Vibhav_thesis_acoustics - BCFU_motiflvl.csv",
  "MLFB",   "Note level",  "Vibhav_thesis_acoustics - MLFB_notelvl.csv",
  "MLFB",   "Motif level", "Vibhav_thesis_acoustics - MLFB_motiflvl.csv",
  "PUSB",   "Note level",  "Vibhav_thesis_acoustics - PUSB_notelvl.csv",
  "PUSB",   "Motif level", "Vibhav_thesis_acoustics - PUSB_motiflvl.csv",
  "NIWP",   "Note level",  "Vibhav_thesis_acoustics - NIWP_notelvl.csv",
  "NIWP",   "Motif level", "Vibhav_thesis_acoustics - NIWP_motiflvl.csv",
  "MLTR", "Note level",  "Vibhav_thesis_acoustics - MLTR_notelvl.csv"
)

DROP_COLS <- c(
  "Selection", "View", "Channel",
  "Begin File", "Begin Path",
  "Begin Time (s)", "End Time (s)",
  "Center Time Rel.", "Center Time (s)",
  "LABEL", "Peak Freq Contour (Hz)",
  "PFC Slope (Hz/ms)"
)

# ==========================================================
# STEP A — LOAD + BASIC CLEAN
# Unit = note/motif row directly (no individual aggregation)
# ==========================================================

load_and_clean <- function(filepath, species_name, level_name) {
  
  dat <- read.csv(filepath, check.names = FALSE)
  dat <- dat %>% filter(`SNR NIST Quick (dB)` >= 10)
  
  drop_present <- intersect(DROP_COLS, colnames(dat))
  
  metadata <- data.frame(
    Region  = dat$Region,
    Species = species_name,
    Level   = level_name
  )
  
  acoustic <- dat %>%
    select(-all_of(drop_present), -Region)
  
  keep <- complete.cases(acoustic)
  acoustic  <- acoustic[keep, ]
  metadata  <- metadata[keep, , drop = FALSE]
  
  acoustic <- acoustic %>% mutate(across(everything(), as.numeric))
  
  zero_var <- apply(acoustic, 2, var, na.rm = TRUE) == 0
  if (any(zero_var)) acoustic <- acoustic[, !zero_var]
  
  list(acoustic = acoustic, metadata = metadata)
}

# ==========================================================
# PASS 1 — MASTER VARIABLE LIST
# Built ONCE, globally, pooled across all species/levels
# (z-scored within each species before pooling so no one
#  species' raw scale dominates the correlation structure)
# ==========================================================

cat("\n", rep("=", 60), "\n")
cat("PASS 1 — BUILDING MASTER VARIABLE LIST\n")
cat(rep("=", 60), "\n")

raw_loaded <- vector("list", nrow(file_registry))
for (i in seq_len(nrow(file_registry))) {
  raw_loaded[[i]] <- load_and_clean(
    file_registry$filepath[i],
    file_registry$species[i],
    file_registry$level[i]
  )
}

common_cols <- Reduce(intersect, lapply(raw_loaded, function(x) colnames(x$acoustic)))
cat("\nColumns common to ALL files:", length(common_cols), "\n")

zscored_list <- lapply(raw_loaded, function(x) {
  scale(x$acoustic[, common_cols, drop = FALSE])
})
pooled_z <- do.call(rbind, zscored_list)

cat("Pooled matrix:", nrow(pooled_z), "rows x", ncol(pooled_z), "columns\n")

cor_mat_global  <- cor(pooled_z, use = "complete.obs")
high_cor_global <- findCorrelation(cor_mat_global, cutoff = CORR_CUTOFF)

if (length(high_cor_global) > 0) {
  cat("\nVariables REMOVED globally (r >", CORR_CUTOFF, "):\n")
  cat(colnames(pooled_z)[high_cor_global], "\n")
  master_vars <- colnames(pooled_z)[-high_cor_global]
} else {
  master_vars <- colnames(pooled_z)
}

cat("\n=== MASTER VARIABLE LIST (", length(master_vars), "variables) ===\n")
cat(master_vars, "\n")
writeLines(master_vars, "master_variable_list.txt")
cat("Saved: master_variable_list.txt\n")

# ==========================================================
# PASS 2 — PER SPECIES x LEVEL
# Primary: full-dimensional PERMANOVA on z-scored variables
# Primary viz: NMDS on the same distance matrix
# Secondary viz: PCA (for supplementary reference)
# ==========================================================

run_analysis <- function(loaded_obj, species_name, level_name, master_vars) {
  
  cat("\n", rep("=", 60), "\n")
  cat("SPECIES:", species_name, "| LEVEL:", level_name, "\n")
  cat(rep("=", 60), "\n")
  
  acoustic <- loaded_obj$acoustic[,
                                  intersect(master_vars, colnames(loaded_obj$acoustic)), drop = FALSE]
  metadata <- loaded_obj$metadata
  
  cat("Variables used (master list):", ncol(acoustic), "\n")
  cat("N notes:", nrow(acoustic), "\n")
  cat("Region distribution:\n")
  print(table(metadata$Region))
  
  # --------------------------------------------------------
  # Z-SCORE within this species/level on the FIXED variable set
  # --------------------------------------------------------
  
  X    <- scale(acoustic)
  X_df <- as.data.frame(X)
  
  # --------------------------------------------------------
  # PRIMARY INFERENTIAL STATISTIC:
  # Full-dimensional PERMANOVA on z-scored variables
  # (no PCA reduction — Part 1D.7 of derivation doc)
  # --------------------------------------------------------
  
  full_df <- cbind(metadata, X_df)
  
  perm <- adonis2(
    X_df ~ Region,
    data         = full_df,
    method       = "euclidean",
    permutations = 999
  )
  
  cat("\nPERMANOVA (full-dimensional):\n")
  print(perm)
  
  PDI  <- perm$R2[1]
  pval <- perm$`Pr(>F)`[1]
  
  cat("\nPDI =", round(PDI, 4), "| p =", round(pval, 4), "\n")
  
  # --------------------------------------------------------
  # DISPERSION
  # --------------------------------------------------------
  
  dist_mat  <- dist(X_df, method = "euclidean")
  bd        <- betadisper(dist_mat, metadata$Region)
  disp_test <- permutest(bd, permutations = 999)
  disp      <- tapply(bd$distances, metadata$Region, mean)
  
  npg_disp   <- as.numeric(disp["NPG"])
  spg_disp   <- as.numeric(disp["SPG"])
  disp_ratio <- npg_disp / spg_disp
  disp_pval  <- as.numeric(disp_test$tab$`Pr(>F)`[1])
  
  cat("\nMean distance to centroid — NPG:", round(npg_disp, 4),
      "| SPG:", round(spg_disp, 4), "\n")
  cat("Dispersion ratio (NPG/SPG):", round(disp_ratio, 4),
      "| p:", round(disp_pval, 4), "\n")
  
  # --------------------------------------------------------
  # BOOTSTRAP CI ON PDI
  # Resamples NOTE ROWS within each region (correct unit
  # since we're back to note-level population comparisons)
  # --------------------------------------------------------
  
  boot_pdi <- numeric(N_BOOT)
  for (b in seq_len(N_BOOT)) {
    boot_idx <- unlist(lapply(
      split(seq_len(nrow(full_df)), full_df$Region),
      function(idx) sample(idx, length(idx), replace = TRUE)
    ))
    boot_data <- full_df[boot_idx, ]
    boot_resp <- boot_data[, colnames(X_df), drop = FALSE]
    boot_perm <- tryCatch(
      adonis2(boot_resp ~ Region, data = boot_data,
              method = "euclidean", permutations = 0),
      error = function(e) NULL
    )
    boot_pdi[b] <- if (!is.null(boot_perm)) boot_perm$R2[1] else NA
  }
  
  pdi_ci <- quantile(boot_pdi, c(0.025, 0.975), na.rm = TRUE)
  cat("\nBootstrap 95% CI on PDI: [",
      round(pdi_ci[1], 4), ",", round(pdi_ci[2], 4), "]\n")
  
  # shared subtitle text used on BOTH plots
  subtitle_text <- paste0(
    "PDI = ", round(PDI, 3),
    "  |  p = ", round(pval, 3),
    "  |  n notes NPG/SPG = ",
    sum(metadata$Region == "NPG"), "/",
    sum(metadata$Region == "SPG")
  )
  
  # --------------------------------------------------------
  # PRIMARY VISUALIZATION — NMDS
  # Run on the SAME distance matrix used for PERMANOVA
  # --------------------------------------------------------
  
  nmds_stress <- NA
  nmds_fit <- tryCatch(
    metaMDS(dist_mat, k = 2, trymax = NMDS_TRYMAX, trace = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(nmds_fit)) {
    nmds_stress <- round(nmds_fit$stress, 4)
    cat("\nNMDS stress:", nmds_stress, "\n")
    
    nmds_df <- data.frame(
      NMDS1  = nmds_fit$points[, 1],
      NMDS2  = nmds_fit$points[, 2],
      Region = metadata$Region
    )
    
    p_nmds <- ggplot(nmds_df, aes(NMDS1, NMDS2, colour = Region)) +
      geom_point(alpha = 0.55, size = 1.8) +
      stat_ellipse(linewidth = 1, level = 0.95) +
      annotate("text", x = Inf, y = -Inf,
               label = paste0("Stress = ", nmds_stress),
               hjust = 1.1, vjust = -0.5, size = 3,
               colour = "grey40") +
      labs(
        title    = paste0(species_name, " | ", level_name,
                          "  [PRIMARY — NMDS]"),
        subtitle = subtitle_text,
        x = "NMDS1", y = "NMDS2"
      ) +
      scale_colour_manual(
        values = c("NPG" = "#1D9E75", "SPG" = "#D85A30")
      ) +
      theme_classic() +
      theme(plot.subtitle = element_text(size = 8.5, colour = "grey40"))
    
    fname_nmds <- paste0(species_name, "_",
                         gsub(" ", "_", level_name), "_NMDS.png")
    ggsave(fname_nmds, p_nmds,
           width = PLOT_WIDTH, height = PLOT_HEIGHT,
           dpi = PLOT_DPI, units = "in")
    cat("NMDS plot saved:", fname_nmds, "\n")
    
  } else {
    cat("\nNMDS failed to converge — skipping NMDS plot.\n")
  }
  
  # --------------------------------------------------------
  # SECONDARY VISUALIZATION — PCA
  # Purely for reference; has NO influence on PDI
  # --------------------------------------------------------
  
  pca    <- prcomp(X, scale. = FALSE)
  var_p1 <- round(pca$sdev[1]^2 / sum(pca$sdev^2) * 100, 1)
  var_p2 <- round(pca$sdev[2]^2 / sum(pca$sdev^2) * 100, 1)
  
  pca_df <- data.frame(
    PC1    = pca$x[, 1],
    PC2    = pca$x[, 2],
    Region = metadata$Region
  )
  
  p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = Region)) +
    geom_point(alpha = 0.55, size = 1.8) +
    stat_ellipse(linewidth = 1, level = 0.95) +
    labs(
      title    = paste0(species_name, " | ", level_name,
                        "  [SECONDARY — PCA]"),
      subtitle = subtitle_text,
      x = paste0("PC1 (", var_p1, "%) — secondary plot only"),
      y = paste0("PC2 (", var_p2, "%) — secondary plot only")
    ) +
    scale_colour_manual(
      values = c("NPG" = "#1D9E75", "SPG" = "#D85A30")
    ) +
    theme_classic() +
    theme(plot.subtitle = element_text(size = 8.5, colour = "grey40"))
  
  fname_pca <- paste0(species_name, "_",
                      gsub(" ", "_", level_name), "_PCA_secondary.png")
  ggsave(fname_pca, p_pca,
         width = PLOT_WIDTH, height = PLOT_HEIGHT,
         dpi = PLOT_DPI, units = "in")
  cat("PCA plot saved:", fname_pca, "\n")
  
  # --------------------------------------------------------
  # RETURN
  # --------------------------------------------------------
  
  data.frame(
    Species          = species_name,
    Level            = level_name,
    N_notes_NPG      = as.integer(sum(metadata$Region == "NPG")),
    N_notes_SPG      = as.integer(sum(metadata$Region == "SPG")),
    Variables_used   = as.integer(ncol(acoustic)),
    PDI              = round(PDI,       4),
    PDI_CI_low       = round(pdi_ci[1], 4),
    PDI_CI_high      = round(pdi_ci[2], 4),
    PDI_pvalue       = round(pval,      4),
    NMDS_stress      = nmds_stress,
    NPG_dispersion   = round(npg_disp,   4),
    SPG_dispersion   = round(spg_disp,   4),
    Dispersion_ratio = round(disp_ratio, 4),
    Dispersion_pvalue= round(disp_pval,  4),
    stringsAsFactors = FALSE
  )
}

# ==========================================================
# RUN ALL
# ==========================================================

cat("\n", rep("=", 60), "\n")
cat("PASS 2 — PDI ANALYSIS (full-dim PERMANOVA + NMDS + PCA)\n")
cat(rep("=", 60), "\n")

all_results <- list()
for (i in seq_len(nrow(file_registry))) {
  all_results[[i]] <- run_analysis(
    raw_loaded[[i]],
    file_registry$species[i],
    file_registry$level[i],
    master_vars
  )
}

final_results <- bind_rows(all_results)

cat("\n", rep("=", 60), "\n")
cat("FULL RESULTS\n")
cat(rep("=", 60), "\n")
print(final_results, row.names = FALSE)

write.csv(final_results, "PDI_results_v3_FINAL.csv", row.names = FALSE)
cat("\nSaved: PDI_results_v3_FINAL.csv\n")
cat("All plots saved as .png at", PLOT_DPI, "dpi,",
    PLOT_WIDTH, "x", PLOT_HEIGHT, "in\n")
cat("NMDS = primary (_NMDS.png) | PCA = secondary (_PCA_secondary.png)\n")
