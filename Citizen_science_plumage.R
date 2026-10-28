suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(purrr)
  library(stringr)
  library(png)
  library(jpeg)
  library(tiff)
  library(cluster)
  library(scales)
  library(clue)
})

if (!requireNamespace("vegan", quietly = TRUE)) {
  install.packages("vegan")
}
if (!requireNamespace("ggrepel", quietly = TRUE)) {
  install.packages("ggrepel")
}
suppressPackageStartupMessages({
  library(vegan)
  library(ggrepel)
})

set.seed(123)

# Paths
MUSEUM_DIR <- "C:/Users/vibha/Downloads/INWE_dorsal"
CITIZEN_RGB <- "C:/Users/vibha/Downloads/INWE_citizen/RGB"
CITIZEN_MASK <- "C:/Users/vibha/Downloads/INWE_citizen/MASK"
OUTDIR <- "C:/Users/vibha/Downloads/INWE_citizen/INWE_results"

GROUP_ORDER <- c("SAL", "PAL", "NIL")
GROUP_COLOURS <- c(
  SAL = "#E69F00",
  PAL = "#56B4E9",
  NIL = "#009E73"
)

K_PIXELS_PER_SPECIMEN <- 500
K_VALUES <- 2:16
K_DIAG_SILHOUETTE_N <- 2500
N_PERM <- 9999
DPI <- 900

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

for (d in c(
  "01_reference",
  "02_mapping",
  "03_statistics",
  "04_class_interpretation",
  "05_plots"
)) {
  dir.create(
    file.path(OUTDIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!dir.exists(MUSEUM_DIR)) stop("Museum directory not found: ", MUSEUM_DIR)
if (!dir.exists(CITIZEN_RGB)) stop("Citizen RGB directory not found: ", CITIZEN_RGB)
if (!dir.exists(CITIZEN_MASK)) stop("Citizen mask directory not found: ", CITIZEN_MASK)

# sRGB and CIELAB helpers
srgb_to_linear <- function(x) {
  x <- pmin(pmax(x, 0), 1)
  out <- x / 12.92
  hi <- x > 0.04045
  out[hi] <- ((x[hi] + 0.055) / 1.055)^2.4
  out
}

rgb255_to_lab <- function(rgb255) {
  rgb <- as.matrix(rgb255) / 255
  storage.mode(rgb) <- "double"
  lin <- srgb_to_linear(rgb)
  
  R <- lin[, 1]
  G <- lin[, 2]
  B <- lin[, 3]
  
  X <- 0.4124564 * R + 0.3575761 * G + 0.1804375 * B
  Y <- 0.2126729 * R + 0.7151522 * G + 0.0721750 * B
  Z <- 0.0193339 * R + 0.1191920 * G + 0.9503041 * B
  
  f <- function(t) {
    delta <- 6 / 29
    out <- t / (3 * delta^2) + 4 / 29
    hi <- t > delta^3
    out[hi] <- t[hi]^(1 / 3)
    out
  }
  
  fx <- f(X / 0.95047)
  fy <- f(Y)
  fz <- f(Z / 1.08883)
  
  cbind(
    L = 116 * fy - 16,
    a = 500 * (fx - fy),
    b = 200 * (fy - fz)
  )
}

rgb01_to_luminance <- function(rgb01) {
  lin <- srgb_to_linear(as.matrix(rgb01))
  as.numeric(lin %*% c(0.2126, 0.7152, 0.0722))
}

rgb255_to_luminance <- function(rgb255) {
  rgb01_to_luminance(as.matrix(rgb255) / 255)
}

achromatic_contrast <- function(Y) {
  Y <- Y[is.finite(Y)]
  if (length(Y) < 2) return(NA_real_)
  
  p10 <- as.numeric(quantile(Y, 0.10, names = FALSE))
  p90 <- as.numeric(quantile(Y, 0.90, names = FALSE))
  
  if ((p90 + p10) <= 0) return(NA_real_)
  
  (p90 - p10) / (p90 + p10)
}

# Assign pixels to the nearest fixed centre in a*b* space.
nearest_class <- function(X, centres, chunk_size = 100000) {
  X <- as.matrix(X)
  centres <- as.matrix(centres)
  
  result <- integer(nrow(X))
  starts <- seq(1, nrow(X), by = chunk_size)
  
  for (st in starts) {
    en <- min(st + chunk_size - 1, nrow(X))
    Xi <- X[st:en, , drop = FALSE]
    
    d <- sapply(seq_len(nrow(centres)), function(k) {
      rowSums(sweep(Xi, 2, centres[k, ], "-")^2)
    })
    
    result[st:en] <- max.col(-d, ties.method = "first")
  }
  
  result
}

# Read museum reference file
museum_files <- list.files(
  MUSEUM_DIR,
  pattern = "\\.(xlsx|xls|csv)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (!length(museum_files)) {
  stop("No museum Excel/CSV file found in: ", MUSEUM_DIR)
}

profile_files <- museum_files[
  grepl("10000_profile", basename(museum_files), ignore.case = TRUE)
]

museum_file <- if (length(profile_files)) profile_files[1] else museum_files[1]

cat("Museum reference file:", museum_file, "\n")

if (grepl("\\.csv$", museum_file, ignore.case = TRUE)) {
  museum <- read.csv(museum_file, check.names = FALSE)
} else {
  museum <- read_excel(museum_file)
}

names(museum) <- make.unique(trimws(names(museum)))

required_cols <- c("Specimen", "R", "G", "B")
missing_cols <- setdiff(required_cols, names(museum))

if (length(missing_cols)) {
  stop("Missing museum columns: ", paste(missing_cols, collapse = ", "))
}

museum <- museum %>%
  mutate(
    Specimen = as.character(Specimen),
    R = as.numeric(R),
    G = as.numeric(G),
    B = as.numeric(B)
  )

# Convert signed SpecimenJ RGB values back to 0-255 if necessary.
rgb_values <- unlist(museum[, c("R", "G", "B")], use.names = FALSE)

if (
  all(is.finite(rgb_values)) &&
  any(rgb_values < 0) &&
  min(rgb_values) >= -256 &&
  max(rgb_values) <= 0
) {
  message("Converting signed SpecimenJ RGB values to 0-255.")
  museum <- museum %>% mutate(across(c(R, G, B), ~ .x %% 256))
}

rgb_values <- unlist(museum[, c("R", "G", "B")], use.names = FALSE)

if (
  length(rgb_values) &&
  min(rgb_values) >= 0 &&
  max(rgb_values) <= 1
) {
  message("Museum RGB values appear to be 0-1; converting to 0-255.")
  museum <- museum %>% mutate(across(c(R, G, B), ~ .x * 255))
}

museum <- museum %>%
  filter(
    !is.na(Specimen),
    nzchar(Specimen),
    is.finite(R),
    is.finite(G),
    is.finite(B),
    R >= 0,
    G >= 0,
    B >= 0,
    R <= 255,
    G <= 255,
    B <= 255,
    R + G + B > 0
  ) %>%
  mutate(
    total = R + G + B,
    r = R / total,
    g = G / total,
    b = B / total
  )

if (!nrow(museum)) stop("No valid museum RGB pixels remain.")

# Museum photos define reference values; they are not analysis observations.
museum_lab <- rgb255_to_lab(museum[, c("R", "G", "B")])

museum$L_star <- museum_lab[, "L"]
museum$a_star <- museum_lab[, "a"]
museum$b_star <- museum_lab[, "b"]
museum$Y_linear <- rgb255_to_luminance(museum[, c("R", "G", "B")])

write.csv(
  museum,
  file.path(OUTDIR, "01_reference", "museum_RGB_and_Lab_reference_pixels.csv"),
  row.names = FALSE
)

# One summary per museum specimen, giving equal weight to each specimen.
museum_reference_by_specimen <- map_dfr(
  split(museum, museum$Specimen),
  function(x) {
    tibble(
      Specimen = x$Specimen[1],
      Median_L_star = median(x$L_star, na.rm = TRUE),
      Median_a_star = median(x$a_star, na.rm = TRUE),
      Median_b_star = median(x$b_star, na.rm = TRUE),
      AchromaticContrast = achromatic_contrast(x$Y_linear)
    )
  }
)

museum_reference <- tibble(
  N_museum_specimens = nrow(museum_reference_by_specimen),
  Reference_a_star = median(
    museum_reference_by_specimen$Median_a_star,
    na.rm = TRUE
  ),
  Reference_b_star = median(
    museum_reference_by_specimen$Median_b_star,
    na.rm = TRUE
  ),
  Reference_AchromaticContrast = median(
    museum_reference_by_specimen$AchromaticContrast,
    na.rm = TRUE
  )
)

write.csv(
  museum_reference_by_specimen,
  file.path(OUTDIR, "01_reference", "museum_reference_values_by_specimen.csv"),
  row.names = FALSE
)

write.csv(
  museum_reference,
  file.path(OUTDIR, "01_reference", "museum_common_reference_values.csv"),
  row.names = FALSE
)

cat("\nCommon museum reference values:\n")
print(museum_reference)

# Balanced museum sample for K diagnostics and K8 palette fitting.
museum_split <- split(museum, museum$Specimen)

museum_fit <- bind_rows(lapply(museum_split, function(x) {
  n_take <- min(K_PIXELS_PER_SPECIMEN, nrow(x))
  
  x[
    sample(seq_len(nrow(x)), n_take),
    ,
    drop = FALSE
  ]
}))

X_fit <- as.matrix(museum_fit[, c("a_star", "b_star")])

# K diagnostics in a*b* space.
silhouette_n <- min(K_DIAG_SILHOUETTE_N, nrow(X_fit))
silhouette_idx <- sample(seq_len(nrow(X_fit)), silhouette_n)
X_silhouette <- X_fit[silhouette_idx, , drop = FALSE]
D_silhouette <- dist(X_silhouette)

k_diag <- map_dfr(K_VALUES, function(k) {
  km <- kmeans(
    X_fit,
    centers = k,
    nstart = 50,
    iter.max = 200
  )
  
  d <- sapply(seq_len(nrow(km$centers)), function(j) {
    rowSums(sweep(X_silhouette, 2, km$centers[j, ], "-")^2)
  })
  
  silhouette_labels <- max.col(-d, ties.method = "first")
  
  sil_value <- tryCatch({
    if (length(unique(silhouette_labels)) < 2) {
      NA_real_
    } else {
      mean(cluster::silhouette(
        silhouette_labels,
        D_silhouette
      )[, 3])
    }
  }, error = function(e) NA_real_)
  
  tibble(
    K = k,
    WSS = km$tot.withinss,
    Silhouette = sil_value
  )
})

write.csv(
  k_diag,
  file.path(OUTDIR, "01_reference", "K_diagnostics_ab.csv"),
  row.names = FALSE
)

p_wss <- ggplot(k_diag, aes(K, WSS)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  theme_classic(base_size = 16) +
  labs(
    title = "Museum-reference CIELAB a*b* K diagnostics",
    x = "Number of colour classes (K)",
    y = "Within-cluster sum of squares"
  )

p_sil <- ggplot(k_diag, aes(K, Silhouette)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  theme_classic(base_size = 16) +
  labs(
    title = "Museum-reference CIELAB a*b* silhouette",
    x = "Number of colour classes (K)",
    y = "Mean silhouette width"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "K_diagnostics_WSS.png"),
  p_wss, width = 8, height = 6, dpi = DPI
)

ggsave(
  file.path(OUTDIR, "05_plots", "K_diagnostics_silhouette.png"),
  p_sil, width = 8, height = 6, dpi = DPI
)

# Fixed K8 palette:
# fitting coordinates are a* and b*.
# RGB is used only for display swatches.
km8 <- kmeans(
  X_fit,
  centers = 8,
  nstart = 100,
  iter.max = 500
)

museum_fit$Kmeans_Class <- km8$cluster

palette_display <- museum_fit %>%
  group_by(Kmeans_Class) %>%
  summarise(
    R = round(median(R, na.rm = TRUE)),
    G = round(median(G, na.rm = TRUE)),
    B = round(median(B, na.rm = TRUE)),
    Display_Luminance = median(Y_linear, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(Display_Luminance, Kmeans_Class) %>%
  mutate(
    Class = paste0("Class_", row_number()),
    Hex = rgb(R, G, B, maxColorValue = 255)
  )

class_mapping <- palette_display %>%
  select(Kmeans_Class, Class)

museum_k8 <- as.data.frame(km8$centers)
names(museum_k8) <- c("a_star", "b_star")
museum_k8$Kmeans_Class <- seq_len(nrow(museum_k8))

museum_k8 <- museum_k8 %>%
  left_join(class_mapping, by = "Kmeans_Class") %>%
  arrange(match(Class, paste0("Class_", 1:8)))

MUSEUM_PALETTE_K8 <- palette_display %>%
  left_join(
    museum_k8 %>% select(Kmeans_Class, a_star, b_star),
    by = "Kmeans_Class"
  ) %>%
  mutate(
    total = R + G + B,
    r = R / total,
    g = G / total,
    b = B / total
  ) %>%
  arrange(match(Class, paste0("Class_", 1:8)))

K8_ANALYTICAL_CENTRES <- museum_k8 %>%
  select(Class, a_star, b_star)

K8_CENTRE_MATRIX <- as.matrix(
  K8_ANALYTICAL_CENTRES[, c("a_star", "b_star")]
)

write.csv(
  MUSEUM_PALETTE_K8,
  file.path(OUTDIR, "01_reference", "MUSEUM_DERIVED_DISPLAY_PALETTE_K8.csv"),
  row.names = FALSE
)

write.csv(
  museum_k8,
  file.path(OUTDIR, "01_reference", "TRUE_MUSEUM_DERIVED_K8_AB_CENTRES.csv"),
  row.names = FALSE
)

cat("\nFixed museum-derived K8 centres in a*b* space:\n")
print(museum_k8)

palette_plot <- MUSEUM_PALETTE_K8 %>%
  mutate(Class = factor(Class, levels = paste0("Class_", 1:8)))

p_palette <- ggplot(palette_plot, aes(x = Class, y = 1, fill = Class)) +
  geom_tile(width = 0.9, height = 0.8) +
  scale_fill_manual(
    values = setNames(palette_plot$Hex, palette_plot$Class)
  ) +
  coord_cartesian(ylim = c(0.5, 1.5)) +
  theme_void(base_size = 18) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 22),
    axis.text.x = element_text(size = 14, colour = "black")
  ) +
  labs(
    title = "Fixed museum-derived K8 palette (a*b* classification)",
    fill = "Colour class"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "MUSEUM_DERIVED_K8_AB_PALETTE.png"),
  p_palette, width = 12, height = 5, dpi = DPI
)

# Specimen readers
read_rgb_Specimen <- function(path) {
  ext <- tolower(tools::file_ext(path))
  
  x <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported RGB format: ", ext)
  )
  
  if (length(dim(x)) != 3 || dim(x)[3] < 3) {
    stop("RGB Specimen must have at least three channels: ", path)
  }
  
  x <- x[, , 1:3, drop = FALSE]
  
  if (max(x, na.rm = TRUE) > 1) x <- x / 255
  
  x
}

read_mask_Specimen <- function(path) {
  ext <- tolower(tools::file_ext(path))
  
  x <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported mask format: ", ext)
  )
  
  if (length(dim(x)) == 2) {
    m <- x
  } else {
    m <- x[, , 1]
  }
  
  if (max(m, na.rm = TRUE) > 1) m <- m / 255
  
  m
}

find_mask <- function(rgb_file, mask_dir) {
  rgb_stem <- tolower(
    tools::file_path_sans_ext(basename(rgb_file))
  )
  
  sample_id <- sub("_rgb$", "", rgb_stem, ignore.case = TRUE)
  
  mask_files <- list.files(
    mask_dir,
    pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  mask_stems <- tolower(
    tools::file_path_sans_ext(basename(mask_files))
  )
  
  mask_ids <- sub("_mask$", "", mask_stems, ignore.case = TRUE)
  hit <- which(mask_ids == sample_id)
  
  if (length(hit)) return(mask_files[hit[1]])
  
  NA_character_
}

get_subspecies <- function(x) {
  f <- tolower(basename(x))
  
  case_when(
    grepl("^sal", f) ~ "SAL",
    grepl("^pal", f) ~ "PAL",
    grepl("^nil", f) ~ "NIL",
    TRUE ~ NA_character_
  )
}

# Citizen-science Specimens only.
citizen_files <- list.files(
  CITIZEN_RGB,
  pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (!length(citizen_files)) {
  stop("No citizen RGB Specimens found in: ", CITIZEN_RGB)
}

citizen_table <- tibble(
  RGB_File = citizen_files,
  File = basename(citizen_files),
  Subspecies = get_subspecies(citizen_files)
) %>%
  filter(!is.na(Subspecies)) %>%
  mutate(
    MASK_File = map_chr(
      RGB_File,
      find_mask,
      mask_dir = CITIZEN_MASK
    )
  )

cat("\nCitizen-science Specimens:", nrow(citizen_table), "\n")
cat("\nCitizen groups:\n")
print(table(citizen_table$Subspecies))

if (!nrow(citizen_table)) {
  stop("No citizen Specimen filenames begin with SAL, PAL or NIL.")
}

if (any(is.na(citizen_table$MASK_File))) {
  warning(
    sum(is.na(citizen_table$MASK_File)),
    " citizen Specimens have no matching mask and will be skipped."
  )
}

citizen_table <- citizen_table %>%
  filter(!is.na(MASK_File))

write.csv(
  citizen_table,
  file.path(OUTDIR, "02_mapping", "citizen_Specimen_manifest.csv"),
  row.names = FALSE
)

# Citizen processing: every Specimen is classified against the frozen K8 a*b* centres.
process_one_Specimen <- function(rgb_file, mask_file, subspecies) {
  cat("\nProcessing:", basename(rgb_file), "\n")
  
  rgb <- read_rgb_Specimen(rgb_file)
  mask <- read_mask_Specimen(mask_file)
  
  if (
    dim(rgb)[1] != dim(mask)[1] ||
    dim(rgb)[2] != dim(mask)[2]
  ) {
    stop("RGB and mask dimensions do not match.")
  }
  
  keep <- is.finite(mask) & mask > 0.5
  
  if (!any(keep)) stop("Mask has zero foreground pixels.")
  
  dat <- tibble(
    R = as.numeric(rgb[, , 1][keep]),
    G = as.numeric(rgb[, , 2][keep]),
    B = as.numeric(rgb[, , 3][keep])
  ) %>%
    filter(
      is.finite(R),
      is.finite(G),
      is.finite(B),
      R >= 0,
      G >= 0,
      B >= 0
    ) %>%
    mutate(total = R + G + B) %>%
    filter(total > 0) %>%
    mutate(
      r = R / total,
      g = G / total,
      b = B / total
    )
  
  if (!nrow(dat)) stop("No usable dorsal pixels.")
  
  rgb255 <- as.matrix(dat[, c("R", "G", "B")]) * 255
  lab <- rgb255_to_lab(rgb255)
  Y <- rgb01_to_luminance(dat[, c("R", "G", "B")])
  
  dat$L_star <- lab[, "L"]
  dat$a_star <- lab[, "a"]
  dat$b_star <- lab[, "b"]
  dat$Y_linear <- Y
  
  photo_median_L <- median(dat$L_star, na.rm = TRUE)
  photo_median_a <- median(dat$a_star, na.rm = TRUE)
  photo_median_b <- median(dat$b_star, na.rm = TRUE)
  
  relative_a <- photo_median_a - museum_reference$Reference_a_star[1]
  relative_b <- photo_median_b - museum_reference$Reference_b_star[1]
  
  photo_contrast <- achromatic_contrast(dat$Y_linear)
  relative_contrast <- photo_contrast -
    museum_reference$Reference_AchromaticContrast[1]
  
  # K8 assignment occurs in a*b* space, not RGB chromaticity.
  cls <- nearest_class(
    as.matrix(dat[, c("a_star", "b_star")]),
    K8_CENTRE_MATRIX
  )
  
  class_levels <- paste0("Class_", 1:8)
  
  dat$Class <- factor(
    paste0("Class_", cls),
    levels = class_levels
  )
  
  props <- prop.table(
    table(factor(dat$Class, levels = class_levels))
  )
  
  result <- tibble(
    File = basename(rgb_file),
    Subspecies = subspecies,
    N_pixels = nrow(dat),
    Mean_R = mean(dat$R),
    Mean_G = mean(dat$G),
    Mean_B = mean(dat$B),
    Mean_r = mean(dat$r),
    Mean_g = mean(dat$g),
    Mean_b = mean(dat$b),
    Median_L_star = photo_median_L,
    Median_a_star = photo_median_a,
    Median_b_star = photo_median_b,
    a_relative_to_museum = relative_a,
    b_relative_to_museum = relative_b,
    Delta_ab_to_museum = sqrt(relative_a^2 + relative_b^2),
    AchromaticContrast = photo_contrast,
    Relative_achromatic_contrast = relative_contrast
  )
  
  for (k in seq_along(class_levels)) {
    result[[class_levels[k]]] <- as.numeric(props[k])
  }
  
  list(
    composition = result,
    pixels = dat %>%
      mutate(
        File = basename(rgb_file),
        Subspecies = subspecies
      )
  )
}

mapped <- vector("list", nrow(citizen_table))
errors <- vector("list", nrow(citizen_table))

for (i in seq_len(nrow(citizen_table))) {
  mapped[[i]] <- tryCatch(
    process_one_Specimen(
      citizen_table$RGB_File[i],
      citizen_table$MASK_File[i],
      citizen_table$Subspecies[i]
    ),
    error = function(e) {
      errors[[i]] <<- tibble(
        File = citizen_table$File[i],
        Error = conditionMessage(e)
      )
      
      cat(
        "*** FAILED:",
        citizen_table$File[i],
        "|",
        conditionMessage(e),
        "\n"
      )
      
      NULL
    }
  )
}

successful <- !vapply(mapped, is.null, logical(1))

cat("\nSuccessful citizen Specimens:", sum(successful), "/", length(mapped), "\n")

if (any(!successful)) {
  error_table <- bind_rows(errors)
  
  write.csv(
    error_table,
    file.path(OUTDIR, "02_mapping", "mapping_errors.csv"),
    row.names = FALSE
  )
  
  print(error_table)
}

mapped <- mapped[successful]

if (!length(mapped)) stop("No citizen Specimens were successfully processed.")

# Citizen-only observation tables. Museum rows are never appended here.
composition_data <- composition_data %>%
  mutate(Subspecies = factor(Subspecies, levels = GROUP_ORDER))
pixel_data <- bind_rows(lapply(mapped, `[[`, "pixels"))

write.csv(
  composition_data,
  file.path(OUTDIR, "02_mapping", "K8_citizen_colour_compositions.csv"),
  row.names = FALSE
)

write.csv(
  pixel_data,
  file.path(OUTDIR, "02_mapping", "K8_citizen_classified_pixels.csv"),
  row.names = FALSE
)

# Mean K8 composition by citizen-science subspecies.
class_cols <- paste0("Class_", 1:8)
groups <- GROUP_ORDER

mean_comp <- composition_data %>%
  group_by(Subspecies) %>%
  summarise(
    across(all_of(class_cols), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

write.csv(
  mean_comp,
  file.path(OUTDIR, "03_statistics", "mean_K8_composition_by_subspecies.csv"),
  row.names = FALSE
)

print(mean_comp %>% mutate(across(all_of(class_cols), ~ round(.x, 4))))

# Aitchison centroids using citizen-only K8 compositions.
comp_mat <- as.matrix(composition_data[, class_cols])
EPS <- 1e-6
comp_mat <- comp_mat + EPS
comp_mat <- comp_mat / rowSums(comp_mat)

clr_mat <- t(apply(comp_mat, 1, function(x) {
  lx <- log(x)
  lx - mean(lx)
}))

clr_df <- as.data.frame(clr_mat)
names(clr_df) <- class_cols
clr_df$File <- composition_data$File
clr_df$Subspecies <- composition_data$Subspecies

aitchison_centroids <- clr_df %>%
  group_by(Subspecies) %>%
  summarise(
    across(all_of(class_cols), mean),
    .groups = "drop"
  )

write.csv(
  aitchison_centroids,
  file.path(OUTDIR, "03_statistics", "Aitchison_centroids.csv"),
  row.names = FALSE
)

centroid_table <- aitchison_centroids %>%
  filter(Subspecies %in% groups) %>%
  arrange(match(Subspecies, groups))

if (!all(groups %in% as.character(centroid_table$Subspecies))) {
  stop("All three groups SAL, PAL and NIL must have citizen observations.")
}

centroid_mat <- as.matrix(centroid_table[, class_cols])
rownames(centroid_mat) <- as.character(centroid_table$Subspecies)

aitchison_dist <- as.matrix(dist(centroid_mat, method = "euclidean"))

write.csv(
  aitchison_dist,
  file.path(OUTDIR, "03_statistics", "Aitchison_centroid_distance_matrix.csv")
)

cat("\nAitchison centroid distances:\n")
print(round(aitchison_dist, 4))

# Aitchison class contributions, for every pair of citizen groups.
pair_list <- combn(groups, 2, simplify = FALSE)

contribution_results <- map_dfr(pair_list, function(pair) {
  g1 <- pair[1]
  g2 <- pair[2]
  
  delta <- centroid_mat[g1, ] - centroid_mat[g2, ]
  sq <- delta^2
  total_sq <- sum(sq)
  
  tibble(
    Comparison = paste(g1, "vs", g2),
    Class = names(delta),
    Delta_CLR = as.numeric(delta),
    Squared_Difference = as.numeric(sq),
    Contribution_percent = if (total_sq > 0) {
      100 * as.numeric(sq) / total_sq
    } else {
      NA_real_
    }
  )
}) %>%
  left_join(
    MUSEUM_PALETTE_K8 %>% select(Class, R, G, B, Hex, a_star, b_star),
    by = "Class"
  )

write.csv(
  contribution_results,
  file.path(OUTDIR, "04_class_interpretation", "Aitchison_class_contributions.csv"),
  row.names = FALSE
)

# K8 class Kruskal-Wallis statistics across SAL, PAL and NIL.
kw_class <- map_dfr(class_cols, function(cl) {
  d <- composition_data %>%
    select(Subspecies, value = all_of(cl)) %>%
    filter(is.finite(value), !is.na(Subspecies))
  
  if (n_distinct(d$Subspecies) < 2) {
    return(tibble(
      Class = cl,
      Chi_squared = NA_real_,
      df = NA_real_,
      p_value = NA_real_
    ))
  }
  
  kt <- kruskal.test(value ~ droplevels(Subspecies), data = d)
  
  tibble(
    Class = cl,
    Chi_squared = unname(kt$statistic),
    df = unname(kt$parameter),
    p_value = kt$p.value
  )
}) %>%
  mutate(p_BH = p.adjust(p_value, method = "BH"))

write.csv(
  kw_class,
  file.path(OUTDIR, "03_statistics", "K8_class_Kruskal_Wallis.csv"),
  row.names = FALSE
)

# Pairwise Wilcoxon tests for every class and group pair.
pairwise_class <- map_dfr(class_cols, function(cl) {
  map_dfr(pair_list, function(pair) {
    a <- composition_data %>%
      filter(Subspecies == pair[1]) %>%
      pull(all_of(cl))
    
    b <- composition_data %>%
      filter(Subspecies == pair[2]) %>%
      pull(all_of(cl))
    
    p <- if (length(a) >= 2 && length(b) >= 2) {
      wilcox.test(a, b, exact = FALSE)$p.value
    } else {
      NA_real_
    }
    
    tibble(
      Class = cl,
      Group1 = pair[1],
      Group2 = pair[2],
      p_value = p
    )
  })
}) %>%
  group_by(Class) %>%
  mutate(p_BH_within_class = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.csv(
  pairwise_class,
  file.path(OUTDIR, "03_statistics", "K8_class_pairwise_Wilcoxon.csv"),
  row.names = FALSE
)

# Photo-level RGB chromaticity: citizen-science Specimens only.
photo_chroma <- composition_data %>%
  select(File, Subspecies, Mean_R, Mean_G, Mean_B) %>%
  mutate(
    total = Mean_R + Mean_G + Mean_B,
    r = Mean_R / total,
    g = Mean_G / total,
    b = Mean_B / total
  )

write.csv(
  photo_chroma,
  file.path(OUTDIR, "03_statistics", "citizen_photo_chromaticity.csv"),
  row.names = FALSE
)

# Chromaticity Kruskal-Wallis tests.
kw_chroma <- map_dfr(c("r", "g", "b"), function(ch) {
  kt <- kruskal.test(
    photo_chroma[[ch]] ~ droplevels(photo_chroma$Subspecies)
  )
  
  tibble(
    Channel = ch,
    Chi_squared = unname(kt$statistic),
    df = unname(kt$parameter),
    p_value = kt$p.value
  )
}) %>%
  mutate(p_BH = p.adjust(p_value, method = "BH"))

write.csv(
  kw_chroma,
  file.path(OUTDIR, "03_statistics", "chromaticity_Kruskal_Wallis.csv"),
  row.names = FALSE
)

# Chromaticity pairwise Wilcoxon tests.
pairwise_chroma <- map_dfr(c("r", "g", "b"), function(ch) {
  map_dfr(pair_list, function(pair) {
    a <- photo_chroma %>%
      filter(Subspecies == pair[1]) %>%
      pull(all_of(ch))
    
    b <- photo_chroma %>%
      filter(Subspecies == pair[2]) %>%
      pull(all_of(ch))
    
    p <- if (length(a) >= 2 && length(b) >= 2) {
      wilcox.test(a, b, exact = FALSE)$p.value
    } else {
      NA_real_
    }
    
    tibble(
      Channel = ch,
      Group1 = pair[1],
      Group2 = pair[2],
      p_value = p
    )
  })
}) %>%
  group_by(Channel) %>%
  mutate(p_BH = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.csv(
  pairwise_chroma,
  file.path(OUTDIR, "03_statistics", "chromaticity_pairwise_Wilcoxon.csv"),
  row.names = FALSE
)

# K8 composition heatmap.
composition_long <- mean_comp %>%
  pivot_longer(
    cols = all_of(class_cols),
    names_to = "Class",
    values_to = "Proportion"
  )

composition_long$Class <- factor(
  composition_long$Class,
  levels = rev(class_cols)
)

p_heat <- ggplot(
  composition_long,
  aes(x = Subspecies, y = Class, fill = Proportion)
) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.3f", Proportion)), size = 4) +
  scale_fill_gradient(low = "white", high = "black") +
  theme_classic(base_size = 17) +
  labs(
    title = "Mean K8 class abundance in citizen-science photographs",
    x = "Subspecies",
    y = "Colour class",
    fill = "Proportion"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "K8_class_subspecies_heatmap.png"),
  p_heat, width = 8, height = 8, dpi = DPI
)

# Stacked citizen-only K8 composition.
composition_long2 <- mean_comp %>%
  pivot_longer(
    cols = all_of(class_cols),
    names_to = "Class",
    values_to = "Proportion"
  ) %>%
  left_join(MUSEUM_PALETTE_K8 %>% select(Class, Hex), by = "Class")

composition_long2$Class <- factor(
  composition_long2$Class,
  levels = class_cols
)

p_composition <- ggplot(
  composition_long2,
  aes(x = Subspecies, y = Proportion, fill = Class)
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = setNames(MUSEUM_PALETTE_K8$Hex, MUSEUM_PALETTE_K8$Class)
  ) +
  scale_y_continuous(labels = percent_format()) +
  theme_classic(base_size = 18) +
  labs(
    title = "Mean fixed museum-derived K8 colour composition",
    subtitle = "Citizen-science photographs only",
    x = "Subspecies",
    y = "Dorsal pixel proportion",
    fill = "Colour class"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "mean_K8_colour_composition.png"),
  p_composition, width = 9, height = 7, dpi = DPI
)

# Aitchison distance heatmap.
distance_df <- as.data.frame(as.table(aitchison_dist))
names(distance_df) <- c("Group1", "Group2", "Distance")

p_dist <- ggplot(
  distance_df,
  aes(Group1, Group2, fill = Distance)
) +
  geom_tile(colour = "white") +
  geom_text(aes(label = round(Distance, 3)), size = 6) +
  scale_fill_gradient(low = "white", high = "black") +
  theme_classic(base_size = 18) +
  labs(
    title = "Aitchison distances between citizen-science groups",
    x = NULL,
    y = NULL,
    fill = "Aitchison\ndistance"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "Aitchison_centroid_distances.png"),
  p_dist, width = 8, height = 7, dpi = DPI
)

# Aitchison class contribution plot.
p_contribution <- ggplot(
  contribution_results,
  aes(
    x = reorder(Class, Contribution_percent),
    y = Contribution_percent,
    fill = Class
  )
) +
  geom_col(width = 0.75) +
  facet_wrap(~Comparison, scales = "free_y") +
  scale_fill_manual(
    values = setNames(MUSEUM_PALETTE_K8$Hex, MUSEUM_PALETTE_K8$Class)
  ) +
  coord_flip() +
  theme_classic(base_size = 16) +
  theme(legend.position = "none") +
  labs(
    title = "K8 class contributions to Aitchison centroid divergence",
    x = "Colour class",
    y = "Contribution to squared Aitchison distance (%)"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "Aitchison_class_contributions.png"),
  p_contribution, width = 11, height = 8, dpi = DPI
)

# Raw citizen-science RGB chromaticity violin plots.
chroma_long <- photo_chroma %>%
  pivot_longer(
    cols = c(r, g, b),
    names_to = "Channel",
    values_to = "Value"
  )

p_chroma <- ggplot(
  chroma_long,
  aes(x = Subspecies, y = Value, fill = Subspecies)
) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA) +
  facet_wrap(~Channel, scales = "free_y") +
  scale_fill_manual(values = GROUP_COLOURS, drop = FALSE) +
  theme_classic(base_size = 18) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold")
  ) +
  labs(
    title = "Citizen-science dorsal RGB chromaticity",
    x = "Subspecies",
    y = "Chromaticity"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "dorsal_chromaticity_violin.png"),
  p_chroma, width = 11, height = 7, dpi = DPI
)

# Class interpretation table.
class_interpretation <- contribution_results %>%
  left_join(
    mean_comp %>%
      pivot_longer(
        cols = all_of(class_cols),
        names_to = "Class",
        values_to = "Mean_Proportion"
      ) %>%
      pivot_wider(
        names_from = Subspecies,
        values_from = Mean_Proportion,
        names_prefix = "Prop_"
      ),
    by = "Class"
  ) %>%
  left_join(
    kw_class %>% select(Class, KW_p = p_value, KW_p_BH = p_BH),
    by = "Class"
  ) %>%
  mutate(
    Green_index = G / (R + B),
    Yellow_index = (R + G) / 2 - B
  )

write.csv(
  class_interpretation,
  file.path(OUTDIR, "04_class_interpretation", "K8_class_interpretation_master.csv"),
  row.names = FALSE
)

cat("\nMuseum-derived display palette:\n")
print(MUSEUM_PALETTE_K8 %>% select(Class, R, G, B, Hex, a_star, b_star))

cat("\nK8 class Kruskal-Wallis:\n")
print(kw_class %>% mutate(across(where(is.numeric), ~ round(.x, 6))))

cat("\nRGB chromaticity Kruskal-Wallis:\n")
print(kw_chroma %>% mutate(across(where(is.numeric), ~ round(.x, 6))))

# NMDS ordination of citizen-photo K8 compositions.
photo_clr <- clr_df %>%
  select(File, Subspecies, all_of(class_cols))

photo_clr_matrix <- as.matrix(photo_clr[, class_cols])
rownames(photo_clr_matrix) <- make.unique(photo_clr$File)

photo_aitchison <- dist(photo_clr_matrix, method = "euclidean")

nmds <- vegan::metaMDS(
  photo_aitchison,
  k = 2,
  trymax = 100,
  autotransform = FALSE,
  trace = FALSE,
  wascores = FALSE
)

nmds_points <- as.data.frame(vegan::scores(nmds, display = "sites"))
nmds_points$File <- rownames(nmds_points)
names(nmds_points)[1:2] <- c("NMDS1", "NMDS2")

nmds_scores <- photo_clr %>%
  mutate(File_key = make.unique(File)) %>%
  select(File, File_key, Subspecies) %>%
  left_join(
    nmds_points %>% rename(File_key = File),
    by = "File_key"
  )

# PCA on the same CLR-transformed K8 composition matrix.
pca <- prcomp(photo_clr_matrix, center = TRUE, scale. = FALSE)

pca_points <- as.data.frame(pca$x[, 1:2, drop = FALSE])
pca_points$File_key <- rownames(pca_points)

pca_scores <- photo_clr %>%
  mutate(File_key = make.unique(File)) %>%
  select(File, File_key, Subspecies) %>%
  left_join(pca_points, by = "File_key")

variance_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

write.csv(
  nmds_scores,
  file.path(OUTDIR, "02_mapping", "NMDS_scores.csv"),
  row.names = FALSE
)

write.csv(
  pca_scores,
  file.path(OUTDIR, "02_mapping", "PCA_CLR_scores.csv"),
  row.names = FALSE
)

# NMDS group centroids and pairwise Aitchison distances.
nmds_centroids <- nmds_scores %>%
  group_by(Subspecies) %>%
  summarise(
    NMDS1 = mean(NMDS1, na.rm = TRUE),
    NMDS2 = mean(NMDS2, na.rm = TRUE),
    .groups = "drop"
  )

centroid_pairs <- combn(GROUP_ORDER, 2, simplify = FALSE)

nmds_distance_lines <- map_dfr(centroid_pairs, function(pair) {
  p1 <- nmds_centroids %>% filter(Subspecies == pair[1])
  p2 <- nmds_centroids %>% filter(Subspecies == pair[2])
  
  tibble(
    Group1 = pair[1],
    Group2 = pair[2],
    x1 = p1$NMDS1,
    y1 = p1$NMDS2,
    x2 = p2$NMDS1,
    y2 = p2$NMDS2,
    Aitchison_distance = aitchison_dist[pair[1], pair[2]]
  )
})

centroid_labels <- nmds_centroids %>%
  mutate(
    label_x = case_when(
      Subspecies == "SAL" ~ NMDS1 - 0.9,
      Subspecies == "PAL" ~ NMDS1 + 0.9,
      Subspecies == "NIL" ~ NMDS1 + 0.9
    ),
    label_y = case_when(
      Subspecies == "SAL" ~ NMDS2 - 0.9,
      Subspecies == "PAL" ~ NMDS2 + 0.9,
      Subspecies == "NIL" ~ NMDS2 - 0.9
    )
  )

distance_labels <- nmds_distance_lines %>%
  transmute(
    Group1, Group2,
    x = (x1 + x2) / 2,
    y = (y1 + y2) / 2,
    Aitchison_distance
  )

p_nmds <- ggplot(
  nmds_scores,
  aes(x = NMDS1, y = NMDS2, colour = Subspecies)
) +
  geom_point(size = 3, alpha = 0.55) +
  stat_ellipse(
    aes(group = Subspecies),
    type = "t",
    level = 0.80,
    linewidth = 1
  ) +
  geom_segment(
    data = nmds_distance_lines,
    aes(x = x1, y = y1, xend = x2, yend = y2),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 1.1
  ) +
  geom_point(
    data = nmds_centroids,
    aes(x = NMDS1, y = NMDS2),
    inherit.aes = FALSE,
    shape = 23,
    size = 6,
    fill = "white",
    colour = "black",
    stroke = 1.5
  ) +
  geom_label(
    data = centroid_labels,
    aes(x = label_x, y = label_y, label = Subspecies),
    inherit.aes = FALSE,
    colour = "black",
    fill = "white",
    linewidth = 0.3,
    size = 5,
    fontface = "bold"
  ) +
  geom_label(
    data = distance_labels,
    aes(
      x = x,
      y = y,
      label = sprintf("Aitchison = %.3f", Aitchison_distance)
    ),
    inherit.aes = FALSE,
    colour = "black",
    fill = "white",
    linewidth = 0.3,
    size = 3.5
  ) +
  scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
  theme_classic(base_size = 18) +
  labs(
    title = "NMDS of citizen-science dorsal K8 colour composition",
    subtitle = paste0("Aitchison distance | Stress = ", round(nmds$stress, 4)),
    x = "NMDS1",
    y = "NMDS2",
    colour = "Subspecies"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 22),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUTDIR, "05_plots", "NMDS_Aitchison_K8_centroids.png"),
  p_nmds, width = 11, height = 8, dpi = DPI
)

# PCA of citizen-photo K8 compositions.
p_pca <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2, colour = Subspecies)
) +
  geom_point(size = 3, alpha = 0.65) +
  stat_ellipse(
    aes(group = Subspecies),
    type = "t",
    level = 0.80,
    linewidth = 1
  ) +
  scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
  theme_classic(base_size = 18) +
  labs(
    title = "INWE citizen-science dorsal K8 composition PCA",
    subtitle = paste0(
      "PC1 = ", round(variance_explained[1], 1),
      "%; PC2 = ", round(variance_explained[2], 1), "%"
    ),
    x = "PC1",
    y = "PC2",
    colour = "Subspecies"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 22),
    plot.subtitle = element_text(size = 16),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUTDIR, "05_plots", "PCA_CLR_K8_ellipses_only.png"),
  p_pca, width = 11, height = 8, dpi = DPI
)

# NEW ANALYSES: relative CIELAB a*b* and relative achromatic contrast.
# These tables contain citizen photographs only.

relative_features <- c(
  "a_relative_to_museum",
  "b_relative_to_museum",
  "Delta_ab_to_museum",
  "AchromaticContrast",
  "Relative_achromatic_contrast"
)

relative_metrics <- composition_data %>%
  select(
    File,
    Subspecies,
    N_pixels,
    Median_L_star,
    Median_a_star,
    Median_b_star,
    a_relative_to_museum,
    b_relative_to_museum,
    Delta_ab_to_museum,
    AchromaticContrast,
    Relative_achromatic_contrast
  )

write.csv(
  relative_metrics,
  file.path(
    OUTDIR,
    "03_statistics",
    "citizen_photo_relative_ab_achromatic_contrast.csv"
  ),
  row.names = FALSE
)

# Summary statistics per citizen group.
relative_summary <- relative_metrics %>%
  group_by(Subspecies) %>%
  summarise(
    N_photos = n(),
    across(
      all_of(relative_features),
      list(
        mean = ~ mean(.x, na.rm = TRUE),
        median = ~ median(.x, na.rm = TRUE),
        sd = ~ sd(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

write.csv(
  relative_summary,
  file.path(
    OUTDIR,
    "03_statistics",
    "relative_ab_achromatic_summary_by_subspecies.csv"
  ),
  row.names = FALSE
)

# Kruskal-Wallis tests on the added measurements.
relative_kw <- map_dfr(relative_features, function(v) {
  d <- composition_data %>%
    filter(!is.na(Subspecies), is.finite(.data[[v]]))
  
  if (n_distinct(d$Subspecies) < 2) {
    return(tibble(
      Measurement = v,
      Statistic = NA_real_,
      df = NA_real_,
      p_value = NA_real_
    ))
  }
  
  kt <- kruskal.test(
    d[[v]] ~ droplevels(factor(d$Subspecies, levels = GROUP_ORDER))
  )
  
  tibble(
    Measurement = v,
    Statistic = unname(kt$statistic),
    df = unname(kt$parameter),
    p_value = kt$p.value
  )
}) %>%
  mutate(p_BH = p.adjust(p_value, method = "BH"))

write.csv(
  relative_kw,
  file.path(
    OUTDIR,
    "03_statistics",
    "relative_ab_achromatic_Kruskal_Wallis.csv"
  ),
  row.names = FALSE
)

# Pairwise Wilcoxon tests for each added measurement.
relative_pairwise <- map_dfr(relative_features, function(v) {
  map_dfr(pair_list, function(pair) {
    a <- composition_data %>%
      filter(Subspecies == pair[1], is.finite(.data[[v]])) %>%
      pull(all_of(v))
    
    b <- composition_data %>%
      filter(Subspecies == pair[2], is.finite(.data[[v]])) %>%
      pull(all_of(v))
    
    p <- if (length(a) >= 2 && length(b) >= 2) {
      wilcox.test(a, b, exact = FALSE)$p.value
    } else {
      NA_real_
    }
    
    tibble(
      Measurement = v,
      Group1 = pair[1],
      Group2 = pair[2],
      N1 = length(a),
      N2 = length(b),
      Median1 = if (length(a)) median(a) else NA_real_,
      Median2 = if (length(b)) median(b) else NA_real_,
      p_value = p
    )
  }) %>%
    mutate(p_BH_within_measurement = p.adjust(p_value, method = "BH"))
})

write.csv(
  relative_pairwise,
  file.path(
    OUTDIR,
    "03_statistics",
    "relative_ab_achromatic_pairwise_Wilcoxon.csv"
  ),
  row.names = FALSE
)

# Plot: citizen photos' a*b* coordinates relative to the museum reference.
p_relative_ab <- ggplot(
  relative_metrics,
  aes(
    x = a_relative_to_museum,
    y = b_relative_to_museum,
    colour = Subspecies
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 3, alpha = 0.8) +
  scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
  theme_classic(base_size = 17) +
  labs(
    title = "INWE citizen photographs: a*b* relative to museum reference",
    subtitle = "Museum values define the reference; plotted observations are citizen photos only",
    x = "Relative a* (photo median - museum reference median)",
    y = "Relative b* (photo median - museum reference median)",
    colour = "Subspecies"
  )

ggsave(
  file.path(OUTDIR, "05_plots", "citizen_relative_ab_to_museum.png"),
  p_relative_ab, width = 8, height = 6, dpi = DPI
)

# Plot: each citizen photo's contrast minus museum median contrast.
p_relative_contrast <- ggplot(
  relative_metrics,
  aes(
    x = Subspecies,
    y = Relative_achromatic_contrast,
    colour = Subspecies
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.shape = NA, alpha = 0.2) +
  geom_jitter(width = 0.12, size = 2.4, alpha = 0.75) +
  scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
  theme_classic(base_size = 17) +
  labs(
    title = "INWE achromatic contrast relative to museum reference",
    subtitle = "Each citizen photo's contrast minus the museum median contrast",
    x = "Subspecies",
    y = "Relative achromatic contrast",
    colour = "Subspecies"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "citizen_relative_achromatic_contrast.png"
  ),
  p_relative_contrast, width = 8, height = 6, dpi = DPI
)

# Save counts and interpretation notes.
write.csv(
  composition_data %>% count(Subspecies, name = "N_citizen_photos"),
  file.path(OUTDIR, "02_mapping", "INWE_citizen_photo_counts.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "INWE citizen-science plumage analysis",
    "Museum Specimens are used only to derive the fixed K8 palette and common reference values.",
    "Museum Specimens are never included in citizen-science subspecies analyses.",
    "K8 classes are fitted and assigned in CIELAB a*b* space.",
    "The RGB palette swatches are for display only; their RGB values are not the classification coordinates.",
    "Citizen group comparisons use SAL, PAL and NIL observations only.",
    "Relative a* = citizen-photo median a* minus the pooled museum specimen-level median a*.",
    "Relative b* = citizen-photo median b* minus the pooled museum specimen-level median b*.",
    "Relative achromatic contrast = citizen-photo contrast minus pooled museum median contrast.",
    "Achromatic contrast uses (P90 linear luminance - P10 linear luminance)/(P90 + P10).",
    "CIELAB values assume standard sRGB encoding and D65; this is not physical reflectance calibration.",
    "Subtracting a common refrequired_cols erence shifts the coordinate origin but does not correct unknown camera or white-balance differences.",
    "RGB chromaticity is retained as a separate citizen-photo analysis.",
    "Relative colour and contrast statistics and plots are computed from citizen photographs only."
  ),
  file.path(OUTDIR, "README_interpretation.txt")
)

cat("\nINWE ANALYSIS COMPLETE\n")
cat("Museum: fixed palette and reference values only.\n")
cat("Citizen population analyses: SAL, PAL and NIL only.\n")
cat("Output directory:", OUTDIR, "\n")
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
##############################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
##############################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
#######################################################################################
##############################################################################
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(png)
  library(jpeg)
  library(tiff)
  library(scales)
})

set.seed(123)

MUSEUM_CSV <- "C:/Users/vibha/Downloads/INWE_dorsal/10000_profile.csv"
RGB_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/RGB"
MASK_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/MASK"
OUTDIR <- "C:/Users/vibha/Downloads/INWE_citizen/INWE_achromatic_analysis"

K_GRAY <- 8
MAX_MUSEUM_PIXELS_PER_SPECIMEN <- 10000
CHUNK_SIZE <- 100000
GROUP_ORDER <- c("SAL", "PAL", "NIL")
GROUP_COLOURS <- c(SAL = "#E69F00", PAL = "#56B4E9", NIL = "#009E73")
DPI <- 900

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

for (d in c("reference", "results", "plots", "gray_class_maps")) {
  dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(MUSEUM_CSV)) stop("Museum CSV not found: ", MUSEUM_CSV)
if (!dir.exists(RGB_DIR)) stop("Citizen RGB directory not found: ", RGB_DIR)
if (!dir.exists(MASK_DIR)) stop("Citizen mask directory not found: ", MASK_DIR)

# Convert standard sRGB to linear light.
srgb_to_linear <- function(x) {
  x <- pmin(pmax(x, 0), 1)
  ifelse(x <= 0.04045, x / 12.92, ((x + 0.055) / 1.055)^2.4)
}

linear_to_srgb <- function(x) {
  x <- pmin(pmax(x, 0), 1)
  ifelse(x <= 0.0031308, 12.92 * x, 1.055 * x^(1 / 2.4) - 0.055)
}

# Relative luminance from sRGB values in 0-255.
rgb_to_Y <- function(rgb255) {
  rgb01 <- as.matrix(rgb255) / 255
  lin <- srgb_to_linear(rgb01)
  as.numeric(lin %*% c(0.2126, 0.7152, 0.0722))
}

# Relative luminance from sRGB values in 0-1.
rgb01_to_Y <- function(rgb01) {
  lin <- srgb_to_linear(as.matrix(rgb01))
  as.numeric(lin %*% c(0.2126, 0.7152, 0.0722))
}

# Percentile-normalized luminance spread.
contrast_summary <- function(Y) {
  Y <- Y[is.finite(Y)]
  
  if (length(Y) < 2) {
    return(data.frame(P10 = NA_real_, P90 = NA_real_, Contrast = NA_real_))
  }
  
  p10 <- as.numeric(quantile(Y, 0.10, names = FALSE))
  p90 <- as.numeric(quantile(Y, 0.90, names = FALSE))
  
  contrast <- if (p90 + p10 > 0) {
    (p90 - p10) / (p90 + p10)
  } else {
    NA_real_
  }
  
  data.frame(P10 = p10, P90 = p90, Contrast = contrast)
}

# Normalize museum RGB values.
normalise_museum_rgb <- function(x) {
  vals <- unlist(x[, c("R", "G", "B")], use.names = FALSE)
  
  if (!length(vals) || any(!is.finite(vals))) {
    stop("Museum RGB contains missing or non-numeric values.")
  }
  
  if (min(vals) < 0) {
    stop("Negative museum RGB values detected. Check the CSV channel values.")
  }
  
  mx <- max(vals)
  
  if (mx <= 1) {
    x[, c("R", "G", "B")] <- x[, c("R", "G", "B")] * 255
  } else if (mx <= 255) {
    # Already in 0-255 range.
  } else if (mx <= 65535) {
    x[, c("R", "G", "B")] <- x[, c("R", "G", "B")] * (255 / 65535)
  } else {
    stop("Museum RGB values exceed the supported range.")
  }
  
  x
}

# Read citizen RGB images.
read_rgb_image <- function(path) {
  ext <- tolower(tools::file_ext(path))
  
  img <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported RGB image format: ", ext)
  )
  
  if (length(dim(img)) != 3 || dim(img)[3] < 3) {
    stop("Image must have at least three RGB channels: ", path)
  }
  
  if (max(img, na.rm = TRUE) > 1) {
    mx <- max(img, na.rm = TRUE)
    img <- img / if (mx <= 255) 255 else 65535
  }
  
  alpha <- if (dim(img)[3] >= 4) {
    img[, , 4]
  } else {
    matrix(1, nrow = dim(img)[1], ncol = dim(img)[2])
  }
  
  list(RGB = img[, , 1:3, drop = FALSE], Alpha = alpha)
}

# Read masks.
read_mask <- function(path) {
  ext <- tolower(tools::file_ext(path))
  
  m <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported mask format: ", ext)
  )
  
  if (length(dim(m)) == 3) m <- m[, , 1]
  
  if (max(m, na.rm = TRUE) > 1) {
    mx <- max(m, na.rm = TRUE)
    m <- m / if (mx <= 255) 255 else 65535
  }
  
  m
}

# Assign pixels to the nearest fixed luminance centre.
assign_gray_class <- function(Y, centres, chunk_size = CHUNK_SIZE) {
  out <- integer(length(Y))
  starts <- seq(1, length(Y), by = chunk_size)
  
  for (st in starts) {
    en <- min(st + chunk_size - 1, length(Y))
    yi <- Y[st:en]
    distances <- abs(outer(yi, centres, "-"))
    out[st:en] <- max.col(-distances, ties.method = "first")
  }
  
  out
}

# 1. Read museum reference pixels.
museum_raw <- read.csv(
  MUSEUM_CSV,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

names(museum_raw) <- trimws(names(museum_raw))
nms <- tolower(names(museum_raw))

id_idx <- which(nms %in% c("image", "specimen", "file", "filename", "id"))[1]
r_idx <- which(nms == "r")[1]
g_idx <- which(nms == "g")[1]
b_idx <- which(nms == "b")[1]

if (any(is.na(c(id_idx, r_idx, g_idx, b_idx)))) {
  stop(
    "Museum CSV must contain an image/specimen ID plus R, G and B columns. Found: ",
    paste(names(museum_raw), collapse = ", ")
  )
}

museum <- data.frame(
  Image = as.character(museum_raw[[id_idx]]),
  R = suppressWarnings(as.numeric(museum_raw[[r_idx]])),
  G = suppressWarnings(as.numeric(museum_raw[[g_idx]])),
  B = suppressWarnings(as.numeric(museum_raw[[b_idx]]))
) %>%
  filter(
    !is.na(Image),
    nzchar(Image),
    is.finite(R),
    is.finite(G),
    is.finite(B)
  )

museum <- normalise_museum_rgb(museum) %>%
  filter(
    R <= 255,
    G <= 255,
    B <= 255,
    R + G + B > 0
  )
  
  if (!nrow(museum)) stop("No valid museum pixels found.")
  
  museum$Y <- rgb_to_Y(museum[, c("R", "G", "B")])
  
  cat("Museum pixels:", nrow(museum), "\n")
  cat("Museum specimens:", length(unique(museum$Image)), "\n")
  
  # 2. Calculate museum contrast reference.
  museum_groups <- split(museum, museum$Image)
  
  museum_contrast <- map_dfr(names(museum_groups), function(id) {
    x <- museum_groups[[id]]
    cs <- contrast_summary(x$Y)
    
    tibble(
      Image = id,
      N_pixels = nrow(x),
      P10_Y = cs$P10,
      P90_Y = cs$P90,
      AchromaticContrast = cs$Contrast
    )
  })
  
  museum_reference_contrast <- median(
    museum_contrast$AchromaticContrast,
    na.rm = TRUE
  )
  
  if (!is.finite(museum_reference_contrast) ||
      museum_reference_contrast <= .Machine$double.eps) {
    stop("Museum reference contrast is zero or invalid.")
  }
  
  write.csv(
    museum_contrast,
    file.path(OUTDIR, "reference", "museum_contrast_by_specimen.csv"),
    row.names = FALSE
  )
  
  write.csv(
    data.frame(
      N_museum_specimens = nrow(museum_contrast),
      Museum_reference_contrast = museum_reference_contrast
    ),
    file.path(OUTDIR, "reference", "museum_contrast_reference.csv"),
    row.names = FALSE
  )
  
  cat("Museum reference contrast:", museum_reference_contrast, "\n")
  
  # 3. Build the fixed museum-derived K8 grayscale palette.
  set.seed(123)
  museum_split <- split(museum, museum$Image)
  
  museum_palette_sample <- bind_rows(lapply(museum_split, function(x) {
    n_take <- min(MAX_MUSEUM_PIXELS_PER_SPECIMEN, nrow(x))
    x[sample.int(nrow(x), n_take), , drop = FALSE]
  }))
  
  if (length(unique(museum_palette_sample$Y)) < K_GRAY) {
    stop("There are fewer than eight distinct museum luminance values.")
  }
  
  km_gray <- kmeans(
    matrix(museum_palette_sample$Y, ncol = 1),
    centers = K_GRAY,
    nstart = 100,
    iter.max = 500
  )
  
  gray_centres <- sort(as.numeric(km_gray$centers[, 1]))
  gray_srgb <- linear_to_srgb(gray_centres)
  gray_8bit <- round(gray_srgb * 255)
  
  gray_palette <- tibble(
    Class = paste0("Gray_", seq_len(K_GRAY)),
    Centre_Y_linear = gray_centres,
    Display_sRGB = gray_srgb,
    Display_8bit = gray_8bit,
    Hex = rgb(gray_8bit, gray_8bit, gray_8bit, maxColorValue = 255)
  )
  
  write.csv(
    gray_palette,
    file.path(OUTDIR, "reference", "MUSEUM_GRAYSCALE_K8_PALETTE.csv"),
    row.names = FALSE
  )
  
  print(gray_palette)
  
  p_palette <- ggplot(gray_palette, aes(x = Class, y = 1, fill = Class)) +
    geom_tile(width = 0.9, height = 0.8) +
    scale_fill_manual(values = setNames(gray_palette$Hex, gray_palette$Class)) +
    theme_classic(base_size = 16) +
    theme(
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "none"
    ) +
    labs(
      title = "Museum-derived achromatic K8 palette",
      subtitle = "Class centres ordered from darkest to lightest"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "MUSEUM_GRAYSCALE_K8_PALETTE.png"),
    p_palette, width = 10, height = 3, dpi = DPI, bg = "white"
  )
  
  # 4. Find citizen RGB images and matching masks.
  rgb_files <- list.files(
    RGB_DIR,
    pattern = "_RGB\\.(png|jpg|jpeg|tif|tiff)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  mask_files <- list.files(
    MASK_DIR,
    pattern = "\\.(png|jpg|jpeg|tif|tiff)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (!length(rgb_files)) stop("No *_RGB images found.")
  if (!length(mask_files)) stop("No masks found.")
  
  mask_stems <- tools::file_path_sans_ext(basename(mask_files))
  mask_stems <- sub("_MASK$", "", mask_stems, ignore.case = TRUE)
  mask_lookup <- setNames(mask_files, toupper(mask_stems))
  
  citizen_manifest <- map_dfr(rgb_files, function(f) {
    stem <- tools::file_path_sans_ext(basename(f))
    stem <- sub("_RGB$", "", stem, ignore.case = TRUE)
    
    group <- case_when(
      grepl("^SAL", stem, ignore.case = TRUE) ~ "SAL",
      grepl("^PAL", stem, ignore.case = TRUE) ~ "PAL",
      grepl("^NIL", stem, ignore.case = TRUE) ~ "NIL",
      TRUE ~ NA_character_
    )
    
    mask_file <- unname(mask_lookup[toupper(stem)])
    
    tibble(
      File = basename(f),
      Stem = stem,
      RGB_File = f,
      Mask_File = if (length(mask_file)) mask_file[1] else NA_character_,
      Subspecies = group
    )
  })
  
  unmatched <- citizen_manifest %>%
    filter(is.na(Subspecies) | is.na(Mask_File))
  
  if (nrow(unmatched)) {
    write.csv(
      unmatched,
      file.path(OUTDIR, "results", "unmatched_citizen_images.csv"),
      row.names = FALSE
    )
    
    message(
      "Skipping ", nrow(unmatched),
      " files without a group prefix or matching mask."
    )
  }
  
  citizen_manifest <- citizen_manifest %>%
    filter(!is.na(Subspecies), !is.na(Mask_File))
  
  if (!nrow(citizen_manifest)) {
    stop("No citizen images with valid group labels and matching masks.")
  }
  
  # 5. Process each citizen-science photograph.
  process_citizen_image <- function(rgb_file, mask_file, subspecies, stem) {
    img <- read_rgb_image(rgb_file)
    mask <- read_mask(mask_file)
    
    rgb <- img$RGB
    alpha <- img$Alpha
    
    if (
      dim(rgb)[1] != dim(mask)[1] ||
      dim(rgb)[2] != dim(mask)[2]
    ) {
      stop("RGB/mask dimensions do not match: ", stem)
    }
    
    keep <- mask > 0.5 & alpha > 0.5
    
    if (!any(keep)) stop("Mask contains no foreground pixels: ", stem)
    
    rgbmat01 <- cbind(
      as.vector(rgb[, , 1])[keep],
      as.vector(rgb[, , 2])[keep],
      as.vector(rgb[, , 3])[keep]
    )
    
    Y <- rgb01_to_Y(rgbmat01)
    cs <- contrast_summary(Y)
    photo_contrast <- cs$Contrast
    
    contrast_ratio <- if (
      is.finite(photo_contrast) &&
      museum_reference_contrast > .Machine$double.eps
    ) {
      photo_contrast / museum_reference_contrast
    } else {
      NA_real_
    }
    
    contrast_difference <- photo_contrast - museum_reference_contrast
    
    cl <- assign_gray_class(Y, gray_centres)
    class_counts <- tabulate(cl, nbins = K_GRAY)
    class_props <- class_counts / length(cl)
    
    # The commas between all tibble fields are important.
    result <- tibble(
      File = basename(rgb_file),
      Subspecies = subspecies,
      N_pixels = length(Y),
      Median_Y = median(Y, na.rm = TRUE),
      P95_Y = unname(quantile(Y, 0.95, names = FALSE)),
      Prop_above_max_gray_centre = mean(Y > max(gray_centres)),
      Prop_assigned_Gray8 = mean(cl == K_GRAY),
      P10_Y = cs$P10,
      P90_Y = cs$P90,
      AchromaticContrast = photo_contrast,
      Museum_reference_contrast = museum_reference_contrast,
      Contrast_ratio_to_museum = contrast_ratio,
      Contrast_difference_from_museum = contrast_difference
    )
    
    for (k in seq_len(K_GRAY)) {
      result[[paste0("Gray_", k, "_pixels")]] <- class_counts[k]
      result[[paste0("Gray_", k, "_proportion")]] <- class_props[k]
    }
    
    # Save each image's grayscale class map; background is transparent.
    h <- dim(mask)[1]
    w <- dim(mask)[2]
    grey_rgb <- gray_srgb[cl]
    class_map <- array(0, dim = c(h, w, 4))
    
    for (ch in 1:3) {
      channel <- matrix(0, nrow = h, ncol = w)
      channel[keep] <- grey_rgb
      class_map[, , ch] <- channel
    }
    
    alpha_map <- matrix(0, nrow = h, ncol = w)
    alpha_map[keep] <- 1
    class_map[, , 4] <- alpha_map
    
    safe_stem <- gsub("[^A-Za-z0-9_-]", "_", stem)
    
    png::writePNG(
      class_map,
      file.path(
        OUTDIR, "gray_class_maps",
        paste0(safe_stem, "_GrayK8.png")
      )
    )
    
    result
  }
  
  citizen_results <- vector("list", nrow(citizen_manifest))
  errors <- list()
  
  for (i in seq_len(nrow(citizen_manifest))) {
    x <- citizen_manifest[i, ]
    
    citizen_results[[i]] <- tryCatch(
      process_citizen_image(
        x$RGB_File,
        x$Mask_File,
        x$Subspecies,
        x$Stem
      ),
      error = function(e) {
        errors[[length(errors) + 1]] <<- data.frame(
          File = x$File,
          Error = conditionMessage(e)
        )
        message("Failed: ", x$File, " | ", conditionMessage(e))
        NULL
      }
    )
    
    if (i %% 10 == 0 || i == nrow(citizen_manifest)) {
      message("Processed ", i, "/", nrow(citizen_manifest), " citizen images.")
    }
  }
  
  citizen_results <- Filter(Negate(is.null), citizen_results)
  
  if (!length(citizen_results)) {
    stop("No citizen images were processed successfully.")
  }
  
  citizen_data <- bind_rows(citizen_results) %>%
    mutate(Subspecies = factor(Subspecies, levels = GROUP_ORDER))
  
  if (length(errors)) {
    write.csv(
      bind_rows(errors),
      file.path(OUTDIR, "results", "processing_errors.csv"),
      row.names = FALSE
    )
  }
  
  write.csv(
    citizen_data,
    file.path(OUTDIR, "results", "citizen_contrast_ratio_and_grayK8.csv"),
    row.names = FALSE
  )
  
  # 6. Citizen-only summaries and plots.
  gray_prop_cols <- paste0("Gray_", seq_len(K_GRAY), "_proportion")
  
  group_summary <- citizen_data %>%
    group_by(Subspecies) %>%
    summarise(
      N_photos = n(),
      Median_contrast = median(AchromaticContrast, na.rm = TRUE),
      Median_contrast_ratio = median(Contrast_ratio_to_museum, na.rm = TRUE),
      Mean_contrast_ratio = mean(Contrast_ratio_to_museum, na.rm = TRUE),
      Median_contrast_difference = median(
        Contrast_difference_from_museum, na.rm = TRUE
      ),
      across(all_of(gray_prop_cols), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )
  
  write.csv(
    group_summary,
    file.path(OUTDIR, "results", "citizen_group_summary.csv"),
    row.names = FALSE
  )
  
  # A ratio of 1 means the photo contrast equals the museum reference.
  p_ratio <- ggplot(
    citizen_data,
    aes(x = Subspecies, y = Contrast_ratio_to_museum, colour = Subspecies)
  ) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_boxplot(outlier.shape = NA, alpha = 0.2) +
    geom_jitter(width = 0.12, size = 2.5, alpha = 0.75) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 17) +
    labs(
      title = "INWE: achromatic contrast ratio relative to museum",
      subtitle = "Citizen photo contrast / median museum specimen contrast",
      x = "Subspecies",
      y = "Contrast ratio",
      colour = "Subspecies"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_contrast_ratio_by_subspecies.png"),
    p_ratio, width = 8, height = 6, dpi = DPI, bg = "white"
  )
  
  # Mean grayscale-class composition for each citizen group.
  gray_long <- group_summary %>%
    select(Subspecies, all_of(gray_prop_cols)) %>%
    pivot_longer(
      cols = all_of(gray_prop_cols),
      names_to = "Class",
      values_to = "Mean_proportion"
    ) %>%
    mutate(
      Class = sub("_proportion$", "", Class),
      Class = factor(Class, levels = paste0("Gray_", 1:K_GRAY))
    ) %>%
    left_join(gray_palette %>% select(Class, Hex), by = "Class")
  
  p_gray_comp <- ggplot(
    gray_long,
    aes(x = Subspecies, y = Mean_proportion, fill = Class)
  ) +
    geom_col(width = 0.75) +
    scale_fill_manual(values = setNames(gray_palette$Hex, gray_palette$Class)) +
    scale_y_continuous(labels = percent_format()) +
    theme_classic(base_size = 17) +
    labs(
      title = "INWE citizen-science dorsal grayscale composition",
      subtitle = "Pixels assigned to the fixed museum-derived K8 luminance palette",
      x = "Subspecies",
      y = "Mean pixel proportion",
      fill = "Grayscale class"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_grayscale_K8_composition.png"),
    p_gray_comp, width = 9, height = 7, dpi = DPI, bg = "white"
  )
  
  # Kruskal-Wallis test of contrast ratios.
  if (n_distinct(citizen_data$Subspecies) >= 2) {
    kw_ratio <- kruskal.test(
      Contrast_ratio_to_museum ~ Subspecies,
      data = citizen_data
    )
    
    write.csv(
      data.frame(
        N_photos = nrow(citizen_data),
        Statistic = unname(kw_ratio$statistic),
        df = unname(kw_ratio$parameter),
        p_value = kw_ratio$p.value
      ),
      file.path(OUTDIR, "results", "contrast_ratio_Kruskal_Wallis.csv"),
      row.names = FALSE
    )
  }
  
  # Pairwise Wilcoxon tests, with Benjamini-Hochberg correction.
  group_pairs <- combn(GROUP_ORDER, 2, simplify = FALSE)
  
  ratio_pairwise <- map_dfr(group_pairs, function(pair) {
    a <- citizen_data %>%
      filter(Subspecies == pair[1]) %>%
      pull(Contrast_ratio_to_museum)
    
    b <- citizen_data %>%
      filter(Subspecies == pair[2]) %>%
      pull(Contrast_ratio_to_museum)
    
    p <- if (sum(is.finite(a)) >= 2 && sum(is.finite(b)) >= 2) {
      wilcox.test(a, b, exact = FALSE)$p.value
    } else {
      NA_real_
    }
    
    tibble(
      Group1 = pair[1],
      Group2 = pair[2],
      N1 = sum(is.finite(a)),
      N2 = sum(is.finite(b)),
      Median1 = if (any(is.finite(a))) median(a, na.rm = TRUE) else NA_real_,
      Median2 = if (any(is.finite(b))) median(b, na.rm = TRUE) else NA_real_,
      p_value = p
    )
  }) %>%
    mutate(p_BH = p.adjust(p_value, method = "BH"))
  
  write.csv(
    ratio_pairwise,
    file.path(OUTDIR, "results", "contrast_ratio_pairwise_Wilcoxon.csv"),
    row.names = FALSE
  )
  
  writeLines(
    c(
      "INWE achromatic analysis",
      "Museum photos provide the contrast reference and fixed grayscale K8 palette only.",
      "Citizen photographs are the observations in SAL/PAL/NIL comparisons.",
      "Achromatic contrast = (P90 linear luminance - P10 linear luminance)/(P90 + P10).",
      "Contrast ratio = citizen photo contrast / median museum specimen contrast.",
      "Gray_1 through Gray_8 are fixed museum-derived luminance classes ordered dark to light.",
      "Citizen pixel class assignment is by nearest centre in linear luminance space.",
      "The grayscale palette is an image-tonality summary, not an avian visual contrast model.",
      "Images are treated as standard sRGB; unknown camera processing, white balance, illumination and reflectance are not corrected.",
      "If multiple photos depict the same bird, account for repeated individuals in statistical comparisons."
    ),
    file.path(OUTDIR, "README.txt")
  )
  
  cat("\nDone!\n")
  cat("Museum reference contrast:", museum_reference_contrast, "\n")
  cat("Citizen photos analysed:", nrow(citizen_data), "\n")
  cat("Results saved in:", OUTDIR, "\n")
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  suppressPackageStartupMessages({
    library(dplyr)
    library(purrr)
    library(tibble)
    library(ggplot2)
  })
  
  set.seed(123)
  
  MUSEUM_DIR <- "C:/Users/vibha/Downloads/INWE_dorsal"
  MUSEUM_MASK_DIR <- "C:/Users/vibha/Downloads/INWE_dorsal/MASK"
  CITIZEN_RGB_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/RGB"
  CITIZEN_MASK_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/MASK"
  OUTDIR <- "C:/Users/vibha/Downloads/INWE_citizen/INWE_local_contrast_raw_and_reference"
  
  GROUP_ORDER <- c("SAL", "PAL", "NIL")
  GROUP_COLOURS <- c(SAL = "#E69F00", PAL = "#56B4E9", NIL = "#009E73")
  SCALES <- c("0.5%" = 0.005, "1%" = 0.01, "2%" = 0.02)
  PRIMARY_SCALE <- "1%"
  MASK_THRESHOLD <- 0.5
  DPI <- 300
  IMAGE_PATTERN <- "\\.(png|jpg|jpeg|tif|tiff)$"
  
  for (d in c("results", "plots", "qc", "manifests")) {
    dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
  }
  
  if (!dir.exists(CITIZEN_RGB_DIR)) stop("Citizen RGB folder not found: ", CITIZEN_RGB_DIR)
  if (!dir.exists(CITIZEN_MASK_DIR)) stop("Citizen mask folder not found: ", CITIZEN_MASK_DIR)
  if (!dir.exists(MUSEUM_DIR)) stop("Museum image folder not found: ", MUSEUM_DIR)
  
  strip_rgb <- function(x) sub("_RGB$", "", x, ignore.case = TRUE)
  strip_mask <- function(x) sub("_MASK$", "", x, ignore.case = TRUE)
  
  read_rgb <- function(path) {
    ext <- tolower(tools::file_ext(path))
    x <- switch(ext,
                png = png::readPNG(path),
                jpg = jpeg::readJPEG(path),
                jpeg = jpeg::readJPEG(path),
                tif = tiff::readTIFF(path, native = FALSE),
                tiff = tiff::readTIFF(path, native = FALSE),
                stop("Unsupported image format: ", ext)
    )
    
    if (length(dim(x)) != 3 || dim(x)[3] < 3) {
      stop("Expected RGB image: ", path)
    }
    
    if (max(x, na.rm = TRUE) > 1) {
      mx <- max(x, na.rm = TRUE)
      if (mx <= 255) {
        x <- x / 255
      } else if (mx <= 65535) {
        x <- x / 65535
      } else {
        stop("Unexpected RGB range: ", path)
      }
    }
    
    rgb <- x[, , 1:3, drop = FALSE]
    
    if (any(!is.finite(rgb)) ||
        min(rgb, na.rm = TRUE) < 0 ||
        max(rgb, na.rm = TRUE) > 1) {
      stop("RGB values not valid in [0,1]: ", path)
    }
    
    alpha <- if (dim(x)[3] >= 4) {
      x[, , 4]
    } else {
      matrix(1, nrow(x), ncol(x))
    }
    
    list(rgb = rgb, alpha = alpha)
  }
  
  read_mask <- function(path) {
    ext <- tolower(tools::file_ext(path))
    x <- switch(ext,
                png = png::readPNG(path),
                jpg = jpeg::readJPEG(path),
                jpeg = jpeg::readJPEG(path),
                tif = tiff::readTIFF(path, native = FALSE),
                tiff = tiff::readTIFF(path, native = FALSE),
                stop("Unsupported mask format: ", ext)
    )
    
    if (length(dim(x)) == 3) x <- x[, , 1]
    
    if (max(x, na.rm = TRUE) > 1) {
      mx <- max(x, na.rm = TRUE)
      if (mx <= 255) {
        x <- x / 255
      } else if (mx <= 65535) {
        x <- x / 65535
      } else {
        stop("Unexpected mask range: ", path)
      }
    }
    
    x
  }
  
  # Convert standard sRGB values to linear-light luminance.
  srgb_to_linear <- function(x) {
    x <- pmin(pmax(x, 0), 1)
    ifelse(x <= 0.04045, x / 12.92, ((x + 0.055) / 1.055)^2.4)
  }
  
  rgb_to_Y <- function(rgb01) {
    as.numeric(
      srgb_to_linear(as.matrix(rgb01)) %*%
        c(0.2126, 0.7152, 0.0722)
    )
  }
  
  # Match image files to masks using filename stems.
  make_manifest <- function(image_dir, mask_dir, citizen = FALSE) {
    if (!dir.exists(mask_dir)) return(NULL)
    
    images <- list.files(
      image_dir, pattern = IMAGE_PATTERN,
      full.names = TRUE, ignore.case = TRUE
    )
    
    masks <- list.files(
      mask_dir, pattern = IMAGE_PATTERN,
      full.names = TRUE, ignore.case = TRUE
    )
    
    images <- images[
      !grepl(
        "_MASK$",
        tools::file_path_sans_ext(basename(images)),
        ignore.case = TRUE
      )
    ]
    
    if (citizen) {
      stems_all <- tools::file_path_sans_ext(basename(images))
      images <- images[grepl("_RGB$", stems_all, ignore.case = TRUE)]
    }
    
    if (!length(images)) return(NULL)
    
    mask_keys <- tolower(
      strip_mask(tools::file_path_sans_ext(basename(masks)))
    )
    
    image_stems <- tools::file_path_sans_ext(basename(images))
    keys <- tolower(strip_rgb(image_stems))
    
    bind_rows(lapply(seq_along(images), function(i) {
      hits <- which(mask_keys == keys[i])
      
      group <- if (!citizen) {
        "MUSEUM"
      } else if (grepl("^SAL", keys[i], ignore.case = TRUE)) {
        "SAL"
      } else if (grepl("^PAL", keys[i], ignore.case = TRUE)) {
        "PAL"
      } else if (grepl("^NIL", keys[i], ignore.case = TRUE)) {
        "NIL"
      } else {
        NA_character_
      }
      
      tibble(
        File = basename(images[i]),
        Stem = keys[i],
        Image_File = images[i],
        Mask_File = if (length(hits)) masks[hits[1]] else NA_character_,
        Group = group,
        Duplicate_mask_match = length(hits) > 1
      )
    }))
  }
  
  # Pairwise Michelson-style relative contrast.
  pair_contrast <- function(a, b) {
    den <- a + b
    out <- numeric(length(den))
    
    ok <- is.finite(a) & is.finite(b) &
      den > .Machine$double.eps
    
    out[ok] <- abs(a[ok] - b[ok]) / den[ok]
    
    # Two zero-luminance pixels have no brightness difference.
    out[is.finite(a) & is.finite(b) & !ok] <- 0
    out[!is.finite(a) | !is.finite(b)] <- NA_real_
    
    out
  }
  
  score_direction <- function(Y, keep, r1, c1, r2, c2) {
    if (!length(r1) || !length(c1)) {
      return(list(score = NA_real_, n = 0L))
    }
    
    a <- Y[r1, c1, drop = FALSE]
    b <- Y[r2, c2, drop = FALSE]
    
    valid <- keep[r1, c1, drop = FALSE] &
      keep[r2, c2, drop = FALSE] &
      is.finite(a) & is.finite(b)
    
    if (!any(valid)) {
      return(list(score = NA_real_, n = 0L))
    }
    
    vals <- pair_contrast(a[valid], b[valid])
    
    list(score = mean(vals, na.rm = TRUE), n = sum(valid))
  }
  
  # Compare pixel pairs horizontally, vertically and diagonally.
  local_contrast <- function(Y, keep, offset) {
    h <- nrow(Y)
    w <- ncol(Y)
    out <- list()
    
    add <- function(name, r1, c1, r2, c2) {
      out[[name]] <<- score_direction(Y, keep, r1, c1, r2, c2)
    }
    
    if (offset < w) {
      add(
        "Horizontal", seq_len(h), seq_len(w - offset),
        seq_len(h), seq.int(offset + 1L, w)
      )
    }
    
    if (offset < h) {
      add(
        "Vertical", seq_len(h - offset), seq_len(w),
        seq.int(offset + 1L, h), seq_len(w)
      )
    }
    
    if (offset < h && offset < w) {
      add(
        "Diagonal_down_right",
        seq_len(h - offset), seq_len(w - offset),
        seq.int(offset + 1L, h), seq.int(offset + 1L, w)
      )
      
      add(
        "Diagonal_down_left",
        seq_len(h - offset), seq.int(offset + 1L, w),
        seq.int(offset + 1L, h), seq_len(w - offset)
      )
    }
    
    means <- vapply(out, `[[`, numeric(1), "score")
    counts <- vapply(out, `[[`, integer(1), "n")
    valid_dirs <- is.finite(means)
    
    list(
      score = if (any(valid_dirs)) mean(means[valid_dirs]) else NA_real_,
      pairs = sum(counts),
      directions = sum(valid_dirs),
      means = means,
      counts = counts
    )
  }
  
  process_image <- function(image_file, mask_file, file, group, data_type) {
    im <- read_rgb(image_file)
    mask <- read_mask(mask_file)
    
    rgb <- im$rgb
    alpha <- im$alpha
    h <- dim(rgb)[1]
    w <- dim(rgb)[2]
    
    if (nrow(mask) != h || ncol(mask) != w) {
      stop(
        "Image/mask dimensions differ: ", file,
        " | image ", w, "x", h,
        " vs mask ", ncol(mask), "x", nrow(mask)
      )
    }
    
    keep <- is.finite(mask) & mask > MASK_THRESHOLD &
      is.finite(alpha) & alpha > 0.5
    
    if (!any(keep)) stop("Mask has no foreground pixels: ", file)
    
    mask_fraction <- mean(keep)
    
    if (mask_fraction < 0.01) {
      warning("Mask covers <1% of image; inspect: ", file)
    }
    
    if (mask_fraction > 0.98) {
      warning("Mask covers >98% of image; check foreground/background: ", file)
    }
    
    coords <- which(keep, arr.ind = TRUE)
    bbox_h <- max(coords[, 1]) - min(coords[, 1]) + 1L
    bbox_w <- max(coords[, 2]) - min(coords[, 2]) + 1L
    bbox_long <- max(bbox_h, bbox_w)
    
    rgbmat <- cbind(
      as.vector(rgb[, , 1]),
      as.vector(rgb[, , 2]),
      as.vector(rgb[, , 3])
    )
    
    Y <- matrix(rgb_to_Y(rgbmat), nrow = h, ncol = w)
    Y[!is.finite(Y)] <- NA_real_
    
    bind_rows(lapply(names(SCALES), function(sc) {
      offset <- max(1L, as.integer(round(SCALES[[sc]] * bbox_long)))
      z <- local_contrast(Y, keep, offset)
      dm <- z$means
      dp <- z$counts
      
      getv <- function(x, name) {
        if (name %in% names(x)) unname(x[name]) else NA_real_
      }
      
      getn <- function(x, name) {
        if (name %in% names(x)) as.integer(x[name]) else 0L
      }
      
      tibble(
        Data_type = data_type,
        File = file,
        Stem = tools::file_path_sans_ext(file),
        Group = group,
        Image_width_px = w,
        Image_height_px = h,
        Mask_pixels = sum(keep),
        Mask_fraction = mask_fraction,
        BBox_width_px = bbox_w,
        BBox_height_px = bbox_h,
        BBox_long_side_px = bbox_long,
        Scale = sc,
        Scale_fraction = unname(SCALES[[sc]]),
        Offset_px = offset,
        Local_contrast = z$score,
        N_valid_pairs = z$pairs,
        N_valid_directions = z$directions,
        Contrast_horizontal = getv(dm, "Horizontal"),
        Contrast_vertical = getv(dm, "Vertical"),
        Contrast_diagonal_down_right = getv(dm, "Diagonal_down_right"),
        Contrast_diagonal_down_left = getv(dm, "Diagonal_down_left"),
        Pairs_horizontal = getn(dp, "Horizontal"),
        Pairs_vertical = getn(dp, "Vertical"),
        Pairs_diagonal_down_right = getn(dp, "Diagonal_down_right"),
        Pairs_diagonal_down_left = getn(dp, "Diagonal_down_left")
      )
    }))
  }
  
  run_manifest <- function(manifest, data_type) {
    results <- list()
    errors <- list()
    
    for (i in seq_len(nrow(manifest))) {
      x <- manifest[i, ]
      
      ans <- tryCatch(
        process_image(
          x$Image_File, x$Mask_File, x$File, x$Group, data_type
        ),
        error = function(e) {
          errors[[length(errors) + 1L]] <<- tibble(
            Data_type = data_type,
            File = x$File,
            Error = conditionMessage(e)
          )
          
          message("Failed: ", x$File, " | ", conditionMessage(e))
          NULL
        }
      )
      
      if (!is.null(ans)) results[[length(results) + 1L]] <- ans
      
      if (i %% 10L == 0L || i == nrow(manifest)) {
        message(data_type, ": ", i, "/", nrow(manifest))
      }
    }
    
    list(data = bind_rows(results), errors = bind_rows(errors))
  }
  
  # 1. Citizen-only raw contrast analysis.
  citizen_manifest <- make_manifest(
    CITIZEN_RGB_DIR, CITIZEN_MASK_DIR, citizen = TRUE
  )
  
  if (is.null(citizen_manifest)) {
    stop("No citizen *_RGB images found in: ", CITIZEN_RGB_DIR)
  }
  
  write.csv(
    citizen_manifest,
    file.path(OUTDIR, "manifests", "citizen_image_manifest.csv"),
    row.names = FALSE
  )
  
  write.csv(
    filter(citizen_manifest, is.na(Mask_File) | is.na(Group)),
    file.path(OUTDIR, "qc", "unmatched_citizen_images.csv"),
    row.names = FALSE
  )
  
  citizen_jobs <- filter(
    citizen_manifest, !is.na(Mask_File), !is.na(Group)
  )
  
  if (!nrow(citizen_jobs)) {
    stop("No citizen images have both matching masks and SAL/PAL/NIL labels.")
  }
  
  citizen_run <- run_manifest(citizen_jobs, "Citizen")
  citizen_metrics <- citizen_run$data
  
  if (!nrow(citizen_metrics)) stop("No citizen images processed successfully.")
  
  if (!nrow(citizen_run$errors)) {
    citizen_run$errors <- tibble(
      Data_type = character(), File = character(), Error = character()
    )
  }
  
  write.csv(
    citizen_run$errors,
    file.path(OUTDIR, "qc", "processing_errors_citizen.csv"),
    row.names = FALSE
  )
  
  write.csv(
    citizen_metrics,
    file.path(OUTDIR, "results", "citizen_local_contrast_all_scales.csv"),
    row.names = FALSE
  )
  
  citizen_primary <- filter(
    citizen_metrics,
    Scale == PRIMARY_SCALE, is.finite(Local_contrast)
  )
  
  if (!nrow(citizen_primary)) {
    stop("No valid citizen scores at the primary scale: ", PRIMARY_SCALE)
  }
  
  # 2. Optional museum reference calculation using original images and masks.
  museum_metrics <- tibble()
  museum_errors <- tibble(
    Data_type = character(), File = character(), Error = character()
  )
  
  if (dir.exists(MUSEUM_MASK_DIR)) {
    museum_manifest <- make_manifest(
      MUSEUM_DIR, MUSEUM_MASK_DIR, citizen = FALSE
    )
    
    if (!is.null(museum_manifest)) {
      write.csv(
        museum_manifest,
        file.path(OUTDIR, "manifests", "museum_image_manifest.csv"),
        row.names = FALSE
      )
      
      write.csv(
        filter(museum_manifest, is.na(Mask_File)),
        file.path(OUTDIR, "qc", "unmatched_museum_images.csv"),
        row.names = FALSE
      )
      
      museum_jobs <- filter(museum_manifest, !is.na(Mask_File))
      
      if (nrow(museum_jobs)) {
        museum_run <- run_manifest(museum_jobs, "Museum")
        museum_metrics <- museum_run$data
        
        if (nrow(museum_run$errors)) museum_errors <- museum_run$errors
      }
    }
  } else {
    message(
      "Museum reference step skipped: create ", MUSEUM_MASK_DIR,
      " and add masks matching the original museum images."
    )
  }
  
  write.csv(
    museum_errors,
    file.path(OUTDIR, "qc", "processing_errors_museum.csv"),
    row.names = FALSE
  )
  
  if (nrow(museum_metrics)) {
    write.csv(
      museum_metrics,
      file.path(OUTDIR, "results", "museum_local_contrast_all_scales.csv"),
      row.names = FALSE
    )
  }
  
  # Calculate P10/P90 references separately for each spatial scale.
  reference_ready <- FALSE
  
  if (nrow(museum_metrics)) {
    museum_primary <- filter(
      museum_metrics,
      Scale == PRIMARY_SCALE, is.finite(Local_contrast)
    )
    
    if (nrow(museum_primary) >= 2) {
      if (nrow(museum_primary) < 5) {
        warning("Fewer than five museum images; reference percentiles may be unstable.")
      }
      
      museum_refs <- museum_metrics %>%
        filter(is.finite(Local_contrast)) %>%
        group_by(Scale) %>%
        summarise(
          N_museum_images = n(),
          Museum_low_reference = unname(
            quantile(Local_contrast, 0.10, names = FALSE)
          ),
          Museum_high_reference = unname(
            quantile(Local_contrast, 0.90, names = FALSE)
          ),
          Reference_range = Museum_high_reference - Museum_low_reference,
          Reference_valid = is.finite(Reference_range) &
            Reference_range > .Machine$double.eps,
          .groups = "drop"
        )
      
      write.csv(
        museum_refs,
        file.path(OUTDIR, "results", "museum_local_contrast_reference_anchors_by_scale.csv"),
        row.names = FALSE
      )
      
      primary_ref <- filter(
        museum_refs, Scale == PRIMARY_SCALE, Reference_valid
      )
      
      reference_ready <- nrow(primary_ref) == 1
    } else {
      message("Museum reference step skipped: need at least two valid museum images at the primary scale.")
    }
  }
  
  if (reference_ready) {
    citizen_with_reference <- citizen_metrics %>%
      left_join(museum_refs, by = "Scale") %>%
      mutate(
        Relative_contrast_to_museum = ifelse(
          Reference_valid,
          (Local_contrast - Museum_low_reference) / Reference_range,
          NA_real_
        ),
        Difference_from_museum_low_reference =
          Local_contrast - Museum_low_reference,
        Difference_from_museum_high_reference =
          Local_contrast - Museum_high_reference
      )
    
    write.csv(
      citizen_with_reference,
      file.path(
        OUTDIR, "results",
        "citizen_raw_and_reference_relative_local_contrast_all_scales.csv"
      ),
      row.names = FALSE
    )
    
    primary_ref <- filter(
      museum_refs, Scale == PRIMARY_SCALE, Reference_valid
    )
    
    write.csv(
      primary_ref,
      file.path(OUTDIR, "results", "museum_primary_scale_reference.csv"),
      row.names = FALSE
    )
  } else {
    citizen_with_reference <- citizen_metrics
    message("Only raw citizen scores are available until museum reference images and valid masks are provided.")
  }
  
  # 3. Diagnose whether the three nominal scales collapse to the same pixel offset.
  scale_qc <- bind_rows(museum_metrics, citizen_metrics) %>%
    group_by(Data_type, File) %>%
    summarise(
      N_nominal_scales = n_distinct(Scale),
      N_distinct_offsets = n_distinct(Offset_px),
      Scales_share_offsets = N_distinct_offsets < N_nominal_scales,
      BBox_long_side_px = first(BBox_long_side_px),
      .groups = "drop"
    )
  
  write.csv(
    scale_qc,
    file.path(OUTDIR, "qc", "scale_offset_diagnostics.csv"),
    row.names = FALSE
  )
  
  # 4. Raw citizen-only summary and plot.
  raw_summary <- citizen_primary %>%
    group_by(Group) %>%
    summarise(
      N_images = n(),
      Mean_raw_local_contrast = mean(Local_contrast),
      Median_raw_local_contrast = median(Local_contrast),
      SD_raw_local_contrast = sd(Local_contrast),
      .groups = "drop"
    )
  
  write.csv(
    raw_summary,
    file.path(OUTDIR, "results", "citizen_raw_local_contrast_summary_by_group.csv"),
    row.names = FALSE
  )
  
  p_raw <- ggplot(
    citizen_primary,
    aes(Group, Local_contrast, colour = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.18) +
    geom_jitter(width = 0.12, height = 0, size = 2.3, alpha = 0.75) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 16) +
    labs(
      title = "Citizen-science local achromatic contrast (raw)",
      subtitle = paste0(
        "Local Michelson-style contrast; offset = ", PRIMARY_SCALE,
        " of bird-mask bounding-box long side"
      ),
      x = "Group", y = "Mean local contrast", colour = "Group"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_raw_local_contrast_by_group.png"),
    p_raw, width = 8, height = 6, dpi = DPI, bg = "white"
  )
  
  if (reference_ready) {
    ref_low <- primary_ref$Museum_low_reference[1]
    ref_high <- primary_ref$Museum_high_reference[1]
    ref_range <- primary_ref$Reference_range[1]
    
    p_ref <- ggplot(
      filter(museum_metrics, Scale == PRIMARY_SCALE),
      aes(Local_contrast)
    ) +
      geom_histogram(bins = 12, colour = "white", fill = "grey55") +
      geom_vline(
        xintercept = ref_low, linetype = "dashed",
        colour = "#0072B2", linewidth = 1
      ) +
      geom_vline(
        xintercept = ref_high, linetype = "dashed",
        colour = "#D55E00", linewidth = 1
      ) +
      theme_classic(base_size = 16) +
      labs(
        title = "Museum local-contrast reference distribution",
        subtitle = "Blue = P10 low reference; red = P90 high reference",
        x = "Mean local contrast per museum image",
        y = "Number of images"
      )
    
    ggsave(
      file.path(OUTDIR, "plots", "museum_local_contrast_reference_distribution.png"),
      p_ref, width = 8, height = 6, dpi = DPI, bg = "white"
    )
    
    citizen_primary_ref <- filter(
      citizen_with_reference,
      Scale == PRIMARY_SCALE,
      is.finite(Local_contrast),
      is.finite(Relative_contrast_to_museum)
    )
    
    rel_summary <- citizen_primary_ref %>%
      group_by(Group) %>%
      summarise(
        N_images = n(),
        Mean_relative_contrast = mean(Relative_contrast_to_museum),
        Median_relative_contrast = median(Relative_contrast_to_museum),
        SD_relative_contrast = sd(Relative_contrast_to_museum),
        .groups = "drop"
      )
    
    write.csv(
      rel_summary,
      file.path(OUTDIR, "results", "citizen_relative_local_contrast_summary_by_group.csv"),
      row.names = FALSE
    )
    
    p_rel <- ggplot(
      citizen_primary_ref,
      aes(Group, Relative_contrast_to_museum, colour = Group)
    ) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "#0072B2") +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "#D55E00") +
      geom_boxplot(outlier.shape = NA, alpha = 0.18) +
      geom_jitter(width = 0.12, height = 0, size = 2.3, alpha = 0.75) +
      scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
      theme_classic(base_size = 16) +
      labs(
        title = "Citizen local contrast relative to museum references",
        subtitle = "0 = museum P10; 1 = museum P90; values outside 0–1 are retained",
        x = "Group", y = "Reference-relative contrast", colour = "Group"
      )
    
    ggsave(
      file.path(OUTDIR, "plots", "citizen_reference_relative_local_contrast_by_group.png"),
      p_rel, width = 8, height = 6, dpi = DPI, bg = "white"
    )
    
    p_compare <- ggplot(
      citizen_primary_ref,
      aes(Local_contrast, Relative_contrast_to_museum, colour = Group)
    ) +
      geom_point(size = 2.5, alpha = 0.8) +
      scale_colour_manual(values = GROUP_COLOURS) +
      theme_classic(base_size = 16) +
      labs(
        title = "Raw versus museum-reference-relative contrast",
        subtitle = "Linear rescaling; no new image information is added",
        x = "Raw local contrast",
        y = "Reference-relative contrast",
        colour = "Group"
      )
    
    ggsave(
      file.path(OUTDIR, "plots", "raw_vs_reference_relative_contrast.png"),
      p_compare, width = 8, height = 6, dpi = DPI, bg = "white"
    )
  }
  
  # 5. Test raw citizen contrast whether or not museum references are available.
  if (n_distinct(citizen_primary$Group) >= 2) {
    kw_raw <- kruskal.test(Local_contrast ~ Group, data = citizen_primary)
    
    kw_table <- tibble(
      Metric = "Raw_local_contrast",
      Statistic = unname(kw_raw$statistic),
      df = unname(kw_raw$parameter),
      p_value = kw_raw$p.value
    )
    
    pairs <- combn(
      intersect(GROUP_ORDER, unique(citizen_primary$Group)),
      2, simplify = FALSE
    )
    
    pairwise_raw <- map_dfr(pairs, function(pair) {
      a <- filter(citizen_primary, Group == pair[1])$Local_contrast
      b <- filter(citizen_primary, Group == pair[2])$Local_contrast
      
      p <- if (sum(is.finite(a)) >= 2 && sum(is.finite(b)) >= 2) {
        wilcox.test(a, b, exact = FALSE)$p.value
      } else {
        NA_real_
      }
      
      tibble(
        Metric = "raw", Group1 = pair[1], Group2 = pair[2],
        N1 = sum(is.finite(a)), N2 = sum(is.finite(b)),
        Median1 = median(a, na.rm = TRUE),
        Median2 = median(b, na.rm = TRUE),
        p_value = p
      )
    }) %>%
      mutate(p_BH_within_metric = p.adjust(p_value, method = "BH"))
    
    if (reference_ready) {
      kw_rel <- kruskal.test(
        Relative_contrast_to_museum ~ Group,
        data = citizen_primary_ref
      )
      
      kw_table <- bind_rows(
        kw_table,
        tibble(
          Metric = "Reference_relative_contrast",
          Statistic = unname(kw_rel$statistic),
          df = unname(kw_rel$parameter),
          p_value = kw_rel$p.value
        )
      )
      
      pairwise_rel <- map_dfr(pairs, function(pair) {
        a <- filter(citizen_primary_ref, Group == pair[1])$Relative_contrast_to_museum
        b <- filter(citizen_primary_ref, Group == pair[2])$Relative_contrast_to_museum
        
        p <- if (sum(is.finite(a)) >= 2 && sum(is.finite(b)) >= 2) {
          wilcox.test(a, b, exact = FALSE)$p.value
        } else {
          NA_real_
        }
        
        tibble(
          Metric = "relative", Group1 = pair[1], Group2 = pair[2],
          N1 = sum(is.finite(a)), N2 = sum(is.finite(b)),
          Median1 = median(a, na.rm = TRUE),
          Median2 = median(b, na.rm = TRUE),
          p_value = p
        )
      }) %>%
        mutate(p_BH_within_metric = p.adjust(p_value, method = "BH"))
      
      pairwise_out <- bind_rows(pairwise_raw, pairwise_rel)
      
      rank_check <- summarise(
        citizen_primary_ref,
        Spearman_raw_vs_relative = cor(
          Local_contrast, Relative_contrast_to_museum,
          method = "spearman"
        ),
        Max_abs_formula_error = max(
          abs(
            Relative_contrast_to_museum -
              (Local_contrast - ref_low) / ref_range
          ),
          na.rm = TRUE
        )
      )
      
      write.csv(
        rank_check,
        file.path(OUTDIR, "qc", "raw_relative_rank_check.csv"),
        row.names = FALSE
      )
      
      message(
        "Note: raw and relative rank-test p-values should match; ",
        "reference normalization is a linear rescaling."
      )
    } else {
      pairwise_out <- pairwise_raw
    }
    
    write.csv(
      kw_table,
      file.path(OUTDIR, "results", "Kruskal_Wallis_raw_vs_relative.csv"),
      row.names = FALSE
    )
    
    write.csv(
      pairwise_out,
      file.path(OUTDIR, "results", "pairwise_Wilcoxon_raw_vs_relative.csv"),
      row.names = FALSE
    )
  } else {
    message("Group tests skipped: fewer than two groups have valid primary-scale observations.")
  }
  
  # Sensitivity plot: raw contrast at all three spatial offsets.
  p_scales <- ggplot(
    filter(citizen_metrics, is.finite(Local_contrast)),
    aes(Group, Local_contrast, colour = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.18) +
    geom_jitter(width = 0.1, height = 0, size = 1.8, alpha = 0.65) +
    facet_wrap(~Scale, scales = "free_y") +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 15) +
    labs(
      title = "Local contrast sensitivity to spatial scale",
      x = "Group", y = "Raw local contrast", colour = "Group"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_local_contrast_scale_sensitivity.png"),
    p_scales, width = 11, height = 6, dpi = DPI, bg = "white"
  )
  
  writeLines(c(
    "INWE local achromatic contrast analysis",
    "Primary outcome: mean pairwise local Michelson-style contrast at an offset equal to 1% of the bird-mask bounding-box long side.",
    "RGB is treated as standard sRGB and converted to linear luminance.",
    "Local pair contrast = abs(L1-L2)/(L1+L2); pairs with both luminances zero are assigned contrast 0.",
    "Direction-specific mean contrasts are averaged equally. Sensitivity offsets are 0.5% and 2% of the mask bounding box.",
    "When museum references are available, each spatial scale has its own museum-image P10 and P90 contrast anchors.",
    "Relative score = (citizen raw score - museum P10)/(museum P90 - museum P10). Values outside 0-1 are retained.",
    "Reference normalization rescales the contrast score; it does not correct exposure, illumination, white balance or image processing.",
    "This is a custom image-based measure inspired by LEIA, not full QCPA/LEIA; it does not model receptor noise or avian spatial acuity.",
    "Original museum images and matching masks are required for references. The sampled pixel CSV alone cannot support spatial edge measurement.",
    "Each museum image is treated as one reference observation. Consolidate repeated photographs of the same specimen before defining anchors.",
    "If multiple citizen photographs depict the same bird, account for repeated individuals in statistical comparisons."
  ), file.path(OUTDIR, "README_method_and_interpretation.txt"))
  
  cat("\nDone.\nCitizen primary-scale images:", nrow(citizen_primary), "\n")
  
  if (reference_ready) {
    cat("Museum images for primary reference:", nrow(museum_primary), "\n")
    cat("Museum P10 reference:", ref_low, "\nMuseum P90 reference:", ref_high, "\n")
  } else {
    cat("Museum reference normalization was not available; raw citizen results were saved.\n")
  }
  
  cat("Output folder:", OUTDIR, "\n")
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  #######################################################################################
  ##############################################################################
  
  suppressPackageStartupMessages({
    library(dplyr)
    library(purrr)
    library(tibble)
    library(tidyr)
    library(ggplot2)
    library(png)
    library(jpeg)
    library(tiff)
  })
  
  set.seed(123)
  
  RGB_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/RGB"
  MASK_DIR <- "C:/Users/vibha/Downloads/INWE_citizen/MASK"
  OUTDIR <- "C:/Users/vibha/Downloads/INWE_citizen/INWE_adjacent_pixel_contrast"
  
  GROUP_ORDER <- c("SAL", "PAL", "NIL")
  GROUP_COLOURS <- c(SAL = "#E69F00", PAL = "#56B4E9", NIL = "#009E73")
  MASK_THRESHOLD <- 0.5
  DPI <- 300
  IMAGE_PATTERN <- "\\.(png|jpg|jpeg|tif|tiff)$"
  
  for (d in c("results", "plots", "qc", "manifests")) {
    dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
  }
  
  if (!dir.exists(RGB_DIR)) stop("Citizen RGB folder not found: ", RGB_DIR)
  if (!dir.exists(MASK_DIR)) stop("Citizen mask folder not found: ", MASK_DIR)
  
  normalise_channel_range <- function(x, path) {
    if (any(!is.finite(x))) stop("Non-finite image values: ", path)
    mx <- max(x)
    if (min(x) < 0) stop("Negative image values: ", path)
    if (mx <= 1) return(x)
    if (mx <= 255) return(x / 255)
    if (mx <= 65535) return(x / 65535)
    stop("Unsupported pixel-value range: ", path)
  }
  
  read_rgb <- function(path) {
    ext <- tolower(tools::file_ext(path))
    x <- switch(
      ext,
      png = png::readPNG(path),
      jpg = jpeg::readJPEG(path),
      jpeg = jpeg::readJPEG(path),
      tif = tiff::readTIFF(path, native = FALSE),
      tiff = tiff::readTIFF(path, native = FALSE),
      stop("Unsupported image format: ", path)
    )
    if (length(dim(x)) != 3 || dim(x)[3] < 3) {
      stop("Expected an image with at least 3 channels: ", path)
    }
    x <- normalise_channel_range(x, path)
    alpha <- if (dim(x)[3] >= 4) x[, , 4] else matrix(1, dim(x)[1], dim(x)[2])
    list(rgb = x[, , 1:3, drop = FALSE], alpha = alpha)
  }
  
  read_mask <- function(path) {
    ext <- tolower(tools::file_ext(path))
    x <- switch(
      ext,
      png = png::readPNG(path),
      jpg = jpeg::readJPEG(path),
      jpeg = jpeg::readJPEG(path),
      tif = tiff::readTIFF(path, native = FALSE),
      tiff = tiff::readTIFF(path, native = FALSE),
      stop("Unsupported mask format: ", path)
    )
    if (length(dim(x)) == 3) x <- x[, , 1]
    normalise_channel_range(x, path)
  }
  
  # Linear-light luminance from standard sRGB.
  srgb_to_linear <- function(x) {
    x <- pmin(pmax(x, 0), 1)
    ifelse(x <= 0.04045, x / 12.92, ((x + 0.055) / 1.055)^2.4)
  }
  
  rgb_to_Y <- function(rgb) {
    0.2126 * srgb_to_linear(rgb[, , 1]) +
      0.7152 * srgb_to_linear(rgb[, , 2]) +
      0.0722 * srgb_to_linear(rgb[, , 3])
  }
  
  # Michelson-style contrast for every valid adjacent pixel pair.
  direction_contrast <- function(Y, keep, direction) {
    h <- nrow(Y)
    w <- ncol(Y)
    
    if (direction == "Horizontal") {
      if (w < 2) return(list(sum = 0, n = 0L, mean = NA_real_))
      A <- Y[, seq_len(w - 1L), drop = FALSE]
      B <- Y[, seq.int(2L, w), drop = FALSE]
      kA <- keep[, seq_len(w - 1L), drop = FALSE]
      kB <- keep[, seq.int(2L, w), drop = FALSE]
    } else if (direction == "Vertical") {
      if (h < 2) return(list(sum = 0, n = 0L, mean = NA_real_))
      A <- Y[seq_len(h - 1L), , drop = FALSE]
      B <- Y[seq.int(2L, h), , drop = FALSE]
      kA <- keep[seq_len(h - 1L), , drop = FALSE]
      kB <- keep[seq.int(2L, h), , drop = FALSE]
    } else if (direction == "Diagonal_down_right") {
      if (h < 2 || w < 2) return(list(sum = 0, n = 0L, mean = NA_real_))
      A <- Y[seq_len(h - 1L), seq_len(w - 1L), drop = FALSE]
      B <- Y[seq.int(2L, h), seq.int(2L, w), drop = FALSE]
      kA <- keep[seq_len(h - 1L), seq_len(w - 1L), drop = FALSE]
      kB <- keep[seq.int(2L, h), seq.int(2L, w), drop = FALSE]
    } else if (direction == "Diagonal_down_left") {
      if (h < 2 || w < 2) return(list(sum = 0, n = 0L, mean = NA_real_))
      A <- Y[seq_len(h - 1L), seq.int(2L, w), drop = FALSE]
      B <- Y[seq.int(2L, h), seq_len(w - 1L), drop = FALSE]
      kA <- keep[seq_len(h - 1L), seq.int(2L, w), drop = FALSE]
      kB <- keep[seq.int(2L, h), seq_len(w - 1L), drop = FALSE]
    } else {
      stop("Unknown direction: ", direction)
    }
    
    valid <- kA & kB & is.finite(A) & is.finite(B)
    n <- sum(valid)
    if (n == 0L) return(list(sum = 0, n = 0L, mean = NA_real_))
    
    a <- A[valid]
    b <- B[valid]
    den <- a + b
    contrast <- numeric(length(den))
    positive <- den > .Machine$double.eps
    contrast[positive] <- abs(a[positive] - b[positive]) / den[positive]
    contrast[!positive] <- 0
    
    list(sum = sum(contrast), n = as.integer(n), mean = mean(contrast))
  }
  
  process_photo <- function(rgb_file, mask_file, group) {
    img <- read_rgb(rgb_file)
    mask <- read_mask(mask_file)
    rgb <- img$rgb
    h <- dim(rgb)[1]
    w <- dim(rgb)[2]
    
    if (nrow(mask) != h || ncol(mask) != w) {
      stop("RGB/mask dimensions differ for ", basename(rgb_file))
    }
    
    keep_full <- mask > MASK_THRESHOLD & img$alpha > 0.5
    if (!any(keep_full)) stop("Mask has no foreground pixels.")
    
    rr <- which(rowSums(keep_full) > 0)
    cc <- which(colSums(keep_full) > 0)
    r0 <- min(rr); r1 <- max(rr)
    c0 <- min(cc); c1 <- max(cc)
    
    keep <- keep_full[r0:r1, c0:c1, drop = FALSE]
    rgb_crop <- rgb[r0:r1, c0:c1, , drop = FALSE]
    Y <- rgb_to_Y(rgb_crop)
    Y[!keep] <- NA_real_
    
    bbox_h <- nrow(keep)
    bbox_w <- ncol(keep)
    directions <- c(
      "Horizontal", "Vertical",
      "Diagonal_down_right", "Diagonal_down_left"
    )
    
    ds <- lapply(directions, function(d) direction_contrast(Y, keep, d))
    names(ds) <- directions
    
    direction_means <- vapply(ds, function(z) z$mean, numeric(1))
    direction_counts <- vapply(ds, function(z) z$n, integer(1))
    total_pairs <- sum(direction_counts)
    total_sum <- sum(vapply(ds, function(z) z$sum, numeric(1)))
    overall <- if (total_pairs > 0) total_sum / total_pairs else NA_real_
    
    tibble(
      File = basename(rgb_file),
      Group = group,
      Image_width_px = w,
      Image_height_px = h,
      Mask_pixels = sum(keep_full),
      Mask_fraction = mean(keep_full),
      BBox_width_px = bbox_w,
      BBox_height_px = bbox_h,
      BBox_long_side_px = max(bbox_w, bbox_h),
      Local_contrast_all_adjacent_pairs = overall,
      N_valid_pairs_all_directions = total_pairs,
      Contrast_horizontal = direction_means["Horizontal"],
      Contrast_vertical = direction_means["Vertical"],
      Contrast_diagonal_down_right = direction_means["Diagonal_down_right"],
      Contrast_diagonal_down_left = direction_means["Diagonal_down_left"],
      Pairs_horizontal = direction_counts["Horizontal"],
      Pairs_vertical = direction_counts["Vertical"],
      Pairs_diagonal_down_right = direction_counts["Diagonal_down_right"],
      Pairs_diagonal_down_left = direction_counts["Diagonal_down_left"]
    )
  }
  
  # Match citizen RGB images to their masks.
  rgb_files <- list.files(
    RGB_DIR, pattern = "_RGB\\.(png|jpg|jpeg|tif|tiff)$",
    full.names = TRUE, ignore.case = TRUE
  )
  mask_files <- list.files(
    MASK_DIR, pattern = "_MASK\\.(png|jpg|jpeg|tif|tiff)$",
    full.names = TRUE, ignore.case = TRUE
  )
  
  if (!length(rgb_files)) stop("No *_RGB images found in: ", RGB_DIR)
  if (!length(mask_files)) stop("No *_MASK files found in: ", MASK_DIR)
  
  mask_stem <- tolower(sub(
    "_MASK$", "", tools::file_path_sans_ext(basename(mask_files)),
    ignore.case = TRUE
  ))
  
  manifest <- map_dfr(rgb_files, function(f) {
    stem <- sub(
      "_RGB$", "", tools::file_path_sans_ext(basename(f)),
      ignore.case = TRUE
    )
    hits <- which(mask_stem == tolower(stem))
    
    group <- case_when(
      grepl("^SAL", stem, ignore.case = TRUE) ~ "SAL",
      grepl("^PAL", stem, ignore.case = TRUE) ~ "PAL",
      grepl("^NIL", stem, ignore.case = TRUE) ~ "NIL",
      TRUE ~ NA_character_
    )
    
    tibble(
      File = basename(f),
      Stem = stem,
      RGB_File = f,
      Mask_File = if (length(hits) == 1L) mask_files[hits] else NA_character_,
      N_matching_masks = length(hits),
      Group = group
    )
  })
  
  write.csv(
    manifest,
    file.path(OUTDIR, "manifests", "citizen_image_manifest.csv"),
    row.names = FALSE
  )
  
  write.csv(
    filter(manifest, is.na(Mask_File) | is.na(Group) | N_matching_masks != 1L),
    file.path(OUTDIR, "qc", "unmatched_or_ambiguous_images.csv"),
    row.names = FALSE
  )
  
  jobs <- filter(manifest, !is.na(Mask_File), !is.na(Group), N_matching_masks == 1L)
  if (!nrow(jobs)) stop("No citizen images have matching masks and SAL/PAL/NIL labels.")
  
  results <- list()
  errors <- list()
  
  for (i in seq_len(nrow(jobs))) {
    x <- jobs[i, ]
    ans <- tryCatch(
      process_photo(x$RGB_File, x$Mask_File, x$Group),
      error = function(e) {
        errors[[length(errors) + 1L]] <<- tibble(
          File = x$File, Group = x$Group, Error = conditionMessage(e)
        )
        message("FAILED: ", x$File, " | ", conditionMessage(e))
        NULL
      }
    )
    
    if (!is.null(ans)) results[[length(results) + 1L]] <- ans
    if (i %% 5L == 0L || i == nrow(jobs)) {
      message("Processed ", i, "/", nrow(jobs), " images.")
    }
  }
  
  scores <- bind_rows(results) %>%
    mutate(Group = factor(Group, levels = GROUP_ORDER))
  
  if (!nrow(scores)) stop("No images were processed successfully.")
  
  write.csv(
    scores,
    file.path(OUTDIR, "results", "citizen_local_contrast_all_adjacent_pairs.csv"),
    row.names = FALSE
  )
  
  valid_scores <- scores %>%
    filter(is.finite(Local_contrast_all_adjacent_pairs))
  
  if (!nrow(valid_scores)) stop("No finite local-contrast scores were calculated.")
  
  write.csv(
    if (length(errors)) bind_rows(errors) else
      tibble(File = character(), Group = character(), Error = character()),
    file.path(OUTDIR, "qc", "processing_errors.csv"),
    row.names = FALSE
  )
  
  # One photo-level observation per image.
  group_summary <- valid_scores %>%
    group_by(Group) %>%
    summarise(
      N_photos = n(),
      Median_local_contrast = median(Local_contrast_all_adjacent_pairs),
      Mean_local_contrast = mean(Local_contrast_all_adjacent_pairs),
      SD_local_contrast = sd(Local_contrast_all_adjacent_pairs),
      .groups = "drop"
    )
  
  write.csv(
    group_summary,
    file.path(OUTDIR, "results", "group_summary.csv"),
    row.names = FALSE
  )
  
  p <- ggplot(
    valid_scores,
    aes(Group, Local_contrast_all_adjacent_pairs, colour = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.18) +
    geom_jitter(width = 0.12, height = 0, size = 2.5, alpha = 0.8) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 16) +
    labs(
      title = "INWE citizen-science: local achromatic contrast",
      subtitle = "All valid horizontal, vertical and diagonal adjacent pixel pairs",
      x = "Subspecies group",
      y = "Mean local Michelson-style contrast per photograph",
      colour = "Group"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_local_contrast_all_adjacent_pairs.png"),
    p, width = 9, height = 6.5, dpi = DPI, bg = "white"
  )
  
  # Direction-specific diagnostic plot.
  direction_long <- valid_scores %>%
    select(File, Group, starts_with("Contrast_")) %>%
    pivot_longer(
      starts_with("Contrast_"),
      names_to = "Direction",
      values_to = "Local_contrast"
    ) %>%
    mutate(Direction = recode(
      Direction,
      Contrast_horizontal = "Horizontal",
      Contrast_vertical = "Vertical",
      Contrast_diagonal_down_right = "Diagonal down-right",
      Contrast_diagonal_down_left = "Diagonal down-left"
    ))
  
  p_dir <- ggplot(
    direction_long,
    aes(Group, Local_contrast, colour = Group)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.18) +
    geom_jitter(width = 0.1, height = 0, size = 1.7, alpha = 0.65) +
    facet_wrap(~Direction, nrow = 1) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 13) +
    theme(legend.position = "none") +
    labs(
      title = "Local contrast by neighbour direction",
      x = "Group",
      y = "Mean pairwise contrast"
    )
  
  ggsave(
    file.path(OUTDIR, "plots", "citizen_local_contrast_by_direction.png"),
    p_dir, width = 12, height = 5, dpi = DPI, bg = "white"
  )
  
  # Overall and pairwise tests.
  if (n_distinct(na.omit(valid_scores$Group)) >= 2L) {
    kw <- kruskal.test(
      Local_contrast_all_adjacent_pairs ~ Group,
      data = valid_scores
    )
    
    write.csv(
      tibble(
        N_photos = nrow(valid_scores),
        Statistic = unname(kw$statistic),
        df = unname(kw$parameter),
        p_value = kw$p.value
      ),
      file.path(OUTDIR, "results", "Kruskal_Wallis.csv"),
      row.names = FALSE
    )
    
    present <- GROUP_ORDER[
      GROUP_ORDER %in% as.character(unique(na.omit(valid_scores$Group)))
    ]
    pairs <- combn(present, 2, simplify = FALSE)
    
    pairwise <- map_dfr(pairs, function(pair) {
      a <- filter(valid_scores, Group == pair[1]) %>%
        pull(Local_contrast_all_adjacent_pairs)
      b <- filter(valid_scores, Group == pair[2]) %>%
        pull(Local_contrast_all_adjacent_pairs)
      
      pval <- if (sum(is.finite(a)) >= 2 && sum(is.finite(b)) >= 2) {
        wilcox.test(a, b, exact = FALSE)$p.value
      } else {
        NA_real_
      }
      
      tibble(
        Group1 = pair[1],
        Group2 = pair[2],
        N1 = sum(is.finite(a)),
        N2 = sum(is.finite(b)),
        Median1 = median(a, na.rm = TRUE),
        Median2 = median(b, na.rm = TRUE),
        p_value = pval
      )
    }) %>%
      mutate(p_BH = p.adjust(p_value, method = "BH"))
    
    write.csv(
      pairwise,
      file.path(OUTDIR, "results", "pairwise_Wilcoxon.csv"),
      row.names = FALSE
    )
  }
  
  writeLines(c(
    "INWE citizen-only local achromatic contrast",
    "No museum images, palette or museum reference anchors are used.",
    "Each citizen photograph contributes one image-level score.",
    "Linear luminance is calculated from standard sRGB RGB values.",
    "For every valid adjacent masked pixel pair, contrast = abs(L1-L2)/(L1+L2).",
    "Pairs are evaluated horizontally, vertically and diagonally in both directions.",
    "All valid pair values are pooled into one mean score per photograph, weighted by the number of valid pairs.",
    "This is a custom image-based Michelson-style local contrast measure, not full QCPA/LEIA.",
    "One-pixel neighbourhoods can represent different relative spatial scales in photos with different resolutions.",
    "Sharpening, compression, illumination and mask accuracy can affect local contrast.",
    "If multiple photographs depict the same bird, account for repeated individuals in statistical inference."
  ), file.path(OUTDIR, "README_method.txt"))
  
  cat("\nDone. Successfully processed photos: ", nrow(scores), "\n", sep = "")
  cat("Finite contrast scores used in summaries/tests: ", nrow(valid_scores), "\n", sep = "")
  cat("Outputs: ", OUTDIR, "\n", sep = "")
  print(group_summary)
  
