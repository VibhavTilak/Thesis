# UNIVERSAL MULTI-SPECIES CHROMATIC ANALYSIS
# Pooled species-balanced museum palettes (DORSAL and VENTRAL separately)
# Citizen-science mapping with hue-sector components for OUT_OF_PALETTE pixels
# Important design:
# 1. One UNIVERSAL DORSAL palette pooled across all species' museum dorsal pixels.
# 2. One UNIVERSAL VENTRAL palette pooled across all species with museum ventral data.
# 3. Palette fitting weights species equally, then specimens within species equally,
#    then pixels within each specimen equally.
# 4. K is not fixed at 8. Diagnostics are run over K=8..64 (configurable).
#    The default K is selected from the WSS elbow; manual overrides are available.
# 5. A pixel outside the reference envelope is NOT forced into its nearest colour
#    class and is NOT assigned a zero distance. It is assigned to one of nine
#    common OUT_OF_PALETTE components: eight CIELAB a*b* hue sectors plus a
#    low-chroma neutral sector. Nearest-centre Delta-a*b* is retained as well.
# 8. Photo-level combined analyses are not inferred from unmatched photographs.
#The only thing to note is that your muesum reference should be most robust.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cluster)
  library(vegan)
  library(png)
  library(jpeg)
  library(tiff)
  library(scales)
})

set.seed(123)


ROOT_DIR <- "/mnt/hdd/vishwa/vibhav/plumage"

# Species folders visible in the supplied `ls -R` listing.
SPECIES_CODES <- c(
  "Acin", "Alpo", "Arst", "Arsu", "Cypa", "Cyti", "Duat",
  "Geci", "Hyaz", "Peru", "Poho", "Pyjo", "Zopa"
)

CITIZEN_SUBDIR <- "citizenscience"
PALAGHAT_SUBDIR <- "Palaghat_gap"
GOA_SUBDIR <- "Goa_gap"

OUTDIR <- file.path(ROOT_DIR, "UNIVERSAL_CHROMATIC_RESULTS")

GROUP_ORDER <- c("SPG", "NPG", "SGO", "NGO")
GROUP_COLOURS <- c(
  SPG = "#E69F00",
  NPG = "#56B4E9",
  SGO = "#009E73",
  NGO = "#CC79A7"
)

# Explore progressively finer palettes. Increase the upper end if the selected
# elbow is at the maximum K; do not increase K indefinitely without diagnostics.
K_VALUES <- seq(8L, 80L, by = 4L)

# Leave as NA to use the WSS-knee choice. To override after inspecting the
# diagnostic plots, enter a value that occurs in K_VALUES, e.g. 24L or 32L.
K_OVERRIDE <- c(DORSAL = NA_integer_, VENTRAL = NA_integer_)

# Flag photos/groups with a substantial fraction of pixels outside the pooled
# reference envelope. This is a QC flag, not an exclusion criterion.
HIGH_OUT_OF_PALETTE_FRACTION <- 0.05

K_DIAG_PIXELS_PER_SPECIMEN <- 500L
K_DIAG_MAX_PIXELS_PER_SPECIES <- 10000L
K_DIAG_SILHOUETTE_N <- 1500L
K_DIAG_NSTART <- 25L
K_FINAL_NSTART <- 75L
WEIGHTED_KMEANS_MAX_ITER <- 150L
WEIGHTED_KMEANS_TOL <- 1e-6

LAB_CHUNK_SIZE <- 250000L
DISTANCE_CHUNK_SIZE <- 200000L
EPS <- 1e-6

# A pixel is marked OUT_OF_PALETTE when its nearest-centre Delta-a*b* exceeds
# the 99.5th percentile reference distance for that nearest class. Out-of-palette
# pixels are split into fixed a*b* hue-angle sectors so novel red and blue do not
# collapse into the same compositional component. Very low-chroma pixels use a
# neutral out-of-palette component because hue angle is unstable near a*=b*=0.
OUTLIER_QUANTILE <- 0.995
MIN_CLASS_REFERENCE_N <- 50L
OOP_MIN_CHROMA_AB <- 5
OOP_COMPONENT_NAMES <- c(
  "OOP_NEUTRAL",
  "OOP_HUE_RED",
  "OOP_HUE_RED_YELLOW",
  "OOP_HUE_YELLOW",
  "OOP_HUE_GREEN_YELLOW",
  "OOP_HUE_GREEN",
  "OOP_HUE_GREEN_BLUE",
  "OOP_HUE_BLUE",
  "OOP_HUE_BLUE_RED"
)
MASK_THRESHOLD <- 0.5
IMAGE_PATTERN <- "\\.(png|jpe?g|tiff?)$"
DPI <- 400L
ELLIPSE_LEVEL <- 0.85
N_PERMUTATIONS <- 999L


required_packages <- c(
  "data.table", "dplyr", "tidyr", "ggplot2", "cluster", "vegan",
  "png", "jpeg", "tiff", "scales"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Install required packages first: ",
    paste(missing_packages, collapse = ", "),
    "\nRun install.packages(c(",
    paste(sprintf('"%s"', missing_packages), collapse = ", "),
    "))."
  )
}
if (!dir.exists(ROOT_DIR)) stop("ROOT_DIR does not exist: ", ROOT_DIR)

species_dirs <- file.path(ROOT_DIR, SPECIES_CODES)
missing_species_dirs <- species_dirs[!dir.exists(species_dirs)]
if (length(missing_species_dirs)) {
  warning(
    "These species folders were not found and will be ignored: ",
    paste(basename(missing_species_dirs), collapse = ", ")
  )
}
species_dirs <- species_dirs[dir.exists(species_dirs)]
if (!length(species_dirs)) stop("No species folders were found under ROOT_DIR.")

subdirs <- c(
  "00_manifests",
  "01_reference/DORSAL", "01_reference/VENTRAL",
  "02_mapping/DORSAL", "02_mapping/VENTRAL",
  "03_statistics/DORSAL", "03_statistics/VENTRAL",
  "03_statistics/COMBINED", "03_statistics/CROSS_SPECIES",
  "04_class_interpretation/DORSAL", "04_class_interpretation/VENTRAL",
  "05_plots/reference/DORSAL", "05_plots/reference/VENTRAL",
  "05_plots/cross_species", "05_plots/ordinations",
  "05_plots/MASTER_NMDS"
)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
for (d in subdirs) {
  dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
}



srgb_to_linear <- function(x) {
  x <- pmin(pmax(as.numeric(x), 0), 1)
  out <- x / 12.92
  hi <- x > 0.04045
  out[hi] <- ((x[hi] + 0.055) / 1.055)^2.4
  out
}

rgb01_to_lab <- function(rgb01) {
  rgb <- as.matrix(rgb01)
  if (ncol(rgb) != 3L) stop("RGB matrix must have exactly three columns.")
  lin <- matrix(srgb_to_linear(as.vector(rgb)), ncol = 3L)
  R <- lin[, 1]; G <- lin[, 2]; B <- lin[, 3]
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
    L_star = 116 * fy - 16,
    a_star = 500 * (fx - fy),
    b_star = 200 * (fy - fz)
  )
}

nearest_class <- function(X, centres, chunk_size = DISTANCE_CHUNK_SIZE) {
  X <- as.matrix(X)
  centres <- as.matrix(centres)
  if (ncol(X) != ncol(centres)) stop("X and palette centres differ in dimension.")
  if (!nrow(X)) return(integer(0))

  ans <- integer(nrow(X))
  starts <- seq.int(1L, nrow(X), by = chunk_size)
  for (st in starts) {
    en <- min(st + chunk_size - 1L, nrow(X))
    Xi <- X[st:en, , drop = FALSE]
    d2 <- vapply(seq_len(nrow(centres)), function(k) {
      rowSums(sweep(Xi, 2, centres[k, ], "-")^2)
    }, numeric(nrow(Xi)))
    d2 <- matrix(d2, nrow = nrow(Xi), ncol = nrow(centres))
    ans[st:en] <- max.col(-d2, ties.method = "first")
  }
  ans
}

nearest_delta_ab <- function(X, centres, classes = NULL) {
  X <- as.matrix(X)
  centres <- as.matrix(centres)
  if (is.null(classes)) classes <- nearest_class(X, centres)
  residual <- X - centres[classes, , drop = FALSE]
  sqrt(rowSums(residual^2))
}

weighted_kmeans <- function(X, weights, centres,
                            max_iter = WEIGHTED_KMEANS_MAX_ITER,
                            tol = WEIGHTED_KMEANS_TOL) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  weights <- as.numeric(weights)
  centres <- as.matrix(centres)
  storage.mode(centres) <- "double"

  if (nrow(X) != length(weights)) stop("Weights do not match X rows.")
  if (any(!is.finite(X)) || any(!is.finite(weights)) || any(weights <= 0)) {
    stop("Non-finite coordinates or non-positive palette weights.")
  }

  k <- nrow(centres)
  converged <- FALSE
  for (iter in seq_len(max_iter)) {
    labels <- nearest_class(X, centres)
    counts <- tabulate(labels, nbins = k)
    if (any(counts == 0L)) {
      stop("An empty cluster occurred in the weighted universal palette fit.")
    }

    weighted_sums <- rowsum(X * weights, group = labels, reorder = TRUE)
    weight_sums <- rowsum(matrix(weights, ncol = 1), group = labels, reorder = TRUE)
    weight_sums <- weight_sums[rownames(weighted_sums), , drop = FALSE]
    group_ids <- as.integer(rownames(weighted_sums))

    new_centres <- centres
    new_centres[group_ids, ] <- sweep(
      weighted_sums, 1, weight_sums[, 1], "/"
    )
    shift <- max(sqrt(rowSums((new_centres - centres)^2)))
    centres <- new_centres

    if (shift < tol) {
      converged <- TRUE
      break
    }
  }

  labels <- nearest_class(X, centres)
  residual <- X - centres[labels, , drop = FALSE]

  list(
    centres = centres,
    cluster = labels,
    iter = iter,
    converged = converged,
    weighted_withinss = sum(weights * rowSums(residual^2))
  )
}

choose_wss_knee <- function(k_diag) {
  ok <- is.finite(k_diag$K) & is.finite(k_diag$WSS)
  d <- k_diag[ok, , drop = FALSE]
  if (nrow(d) < 3L) stop("Fewer than three successful K diagnostics; cannot identify a WSS knee.")
  if (diff(range(d$WSS)) == 0) return(d$K[1])

  x <- (d$K - min(d$K)) / (max(d$K) - min(d$K))
  y <- (d$WSS - min(d$WSS)) / (max(d$WSS) - min(d$WSS))

  # Maximum perpendicular distance from the line joining the first and last
  # normalized WSS points. This is a reproducible elbow heuristic, not a
  # substitute for inspecting the WSS and silhouette curves.
  x1 <- x[1]; y1 <- y[1]
  x2 <- x[length(x)]; y2 <- y[length(y)]
  numerator <- abs((y2 - y1) * x - (x2 - x1) * y + x2 * y1 - y2 * x1)
  denominator <- sqrt((y2 - y1)^2 + (x2 - x1)^2)
  d$K[which.max(numerator / denominator)]
}


find_museum_file <- function(species_dir, patch) {
  if (patch == "DORSAL") {
    candidates <- c(
      file.path(species_dir, "full_pixel_DORSAL.csv"),
      file.path(species_dir, "museum", "full_pixel.csv")
    )
  } else {
    candidates <- file.path(species_dir, "full_pixel_VENTRAL.csv")
  }
  hits <- candidates[file.exists(candidates)]
  if (!length(hits)) return(NA_character_)
  hits[1]
}

museum_inventory <- bind_rows(lapply(species_dirs, function(sp_dir) {
  sp <- basename(sp_dir)
  bind_rows(lapply(c("DORSAL", "VENTRAL"), function(patch) {
    path <- find_museum_file(sp_dir, patch)
    data.frame(
      Species = sp,
      Patch = patch,
      Museum_CSV = if (is.na(path)) NA_character_ else path,
      Exists = !is.na(path),
      stringsAsFactors = FALSE
    )
  }))
}))

write.csv(
  museum_inventory,
  file.path(OUTDIR, "00_manifests", "museum_species_patch_inventory.csv"),
  row.names = FALSE
)


read_museum_species_patch <- function(csv_path, species, patch) {
  message("\nReading museum ", patch, " data for ", species, ": ", csv_path)

  required <- c("Image", "Pixel", "R", "G", "B", "ROI_pixels")
  header <- names(data.table::fread(csv_path, nrows = 0L, showProgress = FALSE))
  missing <- setdiff(required, header)
  if (length(missing)) {
    stop(species, " ", patch, " CSV is missing columns: ", paste(missing, collapse = ", "))
  }

  m <- data.table::fread(
    csv_path,
    select = required,
    showProgress = TRUE,
    data.table = TRUE
  )
  m[, Image := as.character(Image)]
  for (nm in c("Pixel", "R", "G", "B", "ROI_pixels")) {
    data.table::set(
      m, j = nm,
      value = suppressWarnings(as.numeric(m[[nm]]))
    )
  }

  if (anyNA(m$Image) || any(!nzchar(m$Image))) {
    stop(species, " ", patch, " CSV contains empty Image values.")
  }
  if (any(!is.finite(m$Pixel)) || any(!is.finite(m$ROI_pixels)) ||
      any(!is.finite(m$R)) || any(!is.finite(m$G)) || any(!is.finite(m$B))) {
    stop(species, " ", patch, " CSV contains missing/non-finite required values.")
  }
  if (any(m$R < 0 | m$R > 255 | m$G < 0 | m$G > 255 |
          m$B < 0 | m$B > 255)) {
    stop(species, " ", patch, " RGB values must be in the 0-255 range.")
  }

  completeness <- m[, .(
    Rows = .N,
    ROI_count = data.table::uniqueN(ROI_pixels),
    Expected = ROI_pixels[1],
    Unique_pixels = data.table::uniqueN(Pixel),
    Min_pixel = min(Pixel),
    Max_pixel = max(Pixel)
  ), by = Image]

  bad <- completeness[
    ROI_count != 1L | Rows != Expected | Unique_pixels != Expected |
      Min_pixel != 1 | Max_pixel != Expected
  ]
  if (nrow(bad)) {
    bad[, Species := species]
    bad[, Patch := patch]
    fwrite(
      bad,
      file.path(OUTDIR, "01_reference", patch,
                paste0(species, "_museum_pixel_completeness_errors.csv"))
    )
    stop(species, " ", patch,
         " museum export contains incomplete/duplicated image pixels.")
  }

  m[, Species := species]
  image_stem <- tools::file_path_sans_ext(basename(m$Image))
  image_stem <- sub(
    "_(dorsal|ventral)(_standardized)?$",
    "", image_stem, ignore.case = TRUE
  )
  image_stem <- sub("_(DORSAL|VENTRAL)$", "", image_stem, ignore.case = TRUE)
  m[, Specimen := image_stem]

  # Convert all exported museum ROI pixels to CIELAB.
  m[, `:=`(L_star = NA_real_, a_star = NA_real_, b_star = NA_real_)]
  for (st in seq.int(1L, nrow(m), by = LAB_CHUNK_SIZE)) {
    en <- min(st + LAB_CHUNK_SIZE - 1L, nrow(m))
    lab <- rgb01_to_lab(as.matrix(m[st:en, .(R, G, B)]) / 255)
    m[st:en, `:=`(
      L_star = lab[, "L_star"],
      a_star = lab[, "a_star"],
      b_star = lab[, "b_star"]
    )]
    if (st == 1L || en == nrow(m) || (st - 1L) %% (LAB_CHUNK_SIZE * 4L) == 0L) {
      message("  Converted ", format(en, big.mark = ","), " / ",
              format(nrow(m), big.mark = ","), " pixels")
    }
  }

  specimen_reference <- m[, .(
    N_pixels = .N,
    N_exact_black = sum(R + G + B == 0),
    Median_L_star = median(L_star, na.rm = TRUE),
    Median_a_star = median(a_star, na.rm = TRUE),
    Median_b_star = median(b_star, na.rm = TRUE)
  ), by = .(Species, Specimen)]

  nonblack <- m[R + G + B > 0 & is.finite(a_star) & is.finite(b_star)]
  if (!nrow(nonblack)) {
    stop("No non-black museum pixels available for ", species, " ", patch, ".")
  }

  diag_by_specimen <- nonblack[, .SD[
    sample.int(.N, min(.N, K_DIAG_PIXELS_PER_SPECIMEN))
  ], by = .(Species, Specimen)]

  diag_by_species <- diag_by_specimen[, .SD[
    sample.int(.N, min(.N, K_DIAG_MAX_PIXELS_PER_SPECIES))
  ], by = Species]

  diagnostic <- diag_by_species[, .(Species, Specimen, a_star, b_star)]

  compact <- nonblack[, .(
    Pixel_Count = .N,
    R_mean = mean(R),
    G_mean = mean(G),
    B_mean = mean(B)
  ), by = .(Species, Specimen, a_star, b_star)]

  list(
    compact = compact,
    diagnostic = diagnostic,
    specimen_reference = specimen_reference,
    total_pixels = nrow(m),
    nonblack_pixels = nrow(nonblack),
    specimens = data.table::uniqueN(m$Specimen)
  )
}

fit_universal_palette <- function(patch) {
  source_rows <- museum_inventory[
    museum_inventory$Patch == patch & museum_inventory$Exists, ,
    drop = FALSE
  ]
  if (!nrow(source_rows)) {
    stop("No museum ", patch, " pixel CSVs were found; cannot fit universal palette.")
  }

  input_data <- lapply(seq_len(nrow(source_rows)), function(i) {
    read_museum_species_patch(
      source_rows$Museum_CSV[i],
      source_rows$Species[i],
      patch
    )
  })

  compact <- data.table::rbindlist(
    lapply(input_data, `[[`, "compact"),
    use.names = TRUE, fill = TRUE
  )
  diagnostic <- data.table::rbindlist(
    lapply(input_data, `[[`, "diagnostic"),
    use.names = TRUE, fill = TRUE
  )
 
  diagnostic_species_n <- diagnostic[, .N, by = Species]
  equal_diagnostic_n <- min(
    K_DIAG_MAX_PIXELS_PER_SPECIES,
    diagnostic_species_n$N
  )
  diagnostic <- diagnostic[, .SD[
    sample.int(.N, equal_diagnostic_n)
  ], by = Species]

  references <- data.table::rbindlist(
    lapply(input_data, `[[`, "specimen_reference"),
    use.names = TRUE, fill = TRUE
  )

  if (!nrow(compact) || !nrow(diagnostic)) {
    stop("No usable museum data remained for the universal ", patch, " palette.")
  }

  specimen_sizes <- compact[, .(
    Specimen_N_pixels = sum(Pixel_Count)
  ), by = .(Species, Specimen)]

  species_specimen_counts <- unique(
    compact[, .(Species, Specimen)]
  )[, .(N_specimens = .N), by = Species]

  compact <- merge(
    compact, specimen_sizes,
    by = c("Species", "Specimen"), all.x = TRUE, sort = FALSE
  )
  compact <- merge(
    compact, species_specimen_counts,
    by = "Species", all.x = TRUE, sort = FALSE
  )
  compact[, Pixel_Weight :=
            Pixel_Count / Specimen_N_pixels / N_specimens]

  ab_weighted <- compact[, .(
    Weight = sum(Pixel_Weight)
  ), by = .(a_star, b_star)]

  X_weighted <- as.matrix(ab_weighted[, .(a_star, b_star)])
  X_diag <- as.matrix(diagnostic[, .(a_star, b_star)])

  unique_diag_n <- nrow(unique(as.data.frame(X_diag)))
  k_values <- K_VALUES[K_VALUES < unique_diag_n]
  if (length(k_values) < 3L) {
    stop("Too few distinct balanced museum coordinates for K diagnostics in ", patch, ".")
  }

  silhouette_n <- min(K_DIAG_SILHOUETTE_N, nrow(X_diag))
  set.seed(123)
  silhouette_idx <- sample.int(nrow(X_diag), silhouette_n)
  X_sil <- X_diag[silhouette_idx, , drop = FALSE]
  D_sil <- stats::dist(X_sil)

  k_rows <- vector("list", length(k_values))
  message("\nRunning universal ", patch, " K diagnostics: ",
          paste(k_values, collapse = ", "))

  for (ii in seq_along(k_values)) {
    k <- k_values[ii]
    message("  K = ", k)

    km <- tryCatch(
      stats::kmeans(
        X_diag,
        centers = k,
        nstart = K_DIAG_NSTART,
        iter.max = 300
      ),
      error = function(e) NULL
    )

    if (is.null(km)) {
      k_rows[[ii]] <- data.frame(K = k, WSS = NA_real_, Silhouette = NA_real_)
      next
    }

    sil_labels <- nearest_class(X_sil, km$centers)
    sil_value <- tryCatch({
      if (length(unique(sil_labels)) < 2L ||
          length(unique(sil_labels)) >= length(sil_labels)) {
        NA_real_
      } else {
        mean(cluster::silhouette(sil_labels, D_sil)[, 3], na.rm = TRUE)
      }
    }, error = function(e) NA_real_)

    k_rows[[ii]] <- data.frame(
      K = k,
      WSS = km$tot.withinss,
      Silhouette = sil_value
    )
  }

  k_diag <- bind_rows(k_rows)
  k_diag <- k_diag[is.finite(k_diag$WSS), , drop = FALSE]
  if (nrow(k_diag) < 3L) {
    stop("Fewer than three successful K fits for ", patch, ".")
  }

  knee_k <- choose_wss_knee(k_diag)
  override_k <- K_OVERRIDE[[patch]]
  if (!is.na(override_k)) {
    if (!(override_k %in% k_diag$K)) {
      stop("K_OVERRIDE for ", patch, " must be one of: ",
           paste(k_diag$K, collapse = ", "))
    }
    selected_k <- as.integer(override_k)
    selection_method <- "manual override"
  } else {
    selected_k <- as.integer(knee_k)
    selection_method <- "WSS elbow heuristic"
  }

  k_diag$Selected_K <- k_diag$K == selected_k
  fwrite(
    as.data.table(k_diag),
    file.path(OUTDIR, "01_reference", patch,
              paste0("UNIVERSAL_", patch, "_K_diagnostics.csv"))
  )

  p_wss <- ggplot(k_diag, aes(K, WSS)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_vline(xintercept = selected_k, linetype = "dashed", colour = "red") +
    theme_classic(base_size = 15) +
    labs(
      title = paste("Universal", patch, "palette: WSS diagnostics"),
      subtitle = paste("Selected K =", selected_k, "(", selection_method, ")"),
      x = "Number of colour classes (K)",
      y = "Within-cluster sum of squares"
    )

  p_sil <- ggplot(k_diag, aes(K, Silhouette)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_vline(xintercept = selected_k, linetype = "dashed", colour = "red") +
    theme_classic(base_size = 15) +
    labs(
      title = paste("Universal", patch, "palette: silhouette diagnostics"),
      subtitle = paste("Selected K =", selected_k, "(", selection_method, ")"),
      x = "Number of colour classes (K)",
      y = "Mean silhouette width"
    )

  ggsave(
    file.path(OUTDIR, "05_plots/reference", patch,
              paste0("UNIVERSAL_", patch, "_K_WSS.png")),
    p_wss, width = 8, height = 6, dpi = DPI, bg = "white"
  )
  ggsave(
    file.path(OUTDIR, "05_plots/reference", patch,
              paste0("UNIVERSAL_", patch, "_K_silhouette.png")),
    p_sil, width = 8, height = 6, dpi = DPI, bg = "white"
  )

  # Use balanced-sample k-means centres to initialize the final weighted fit,
  # then refine using all museum pixels with equal species/specimen weights.
  set.seed(123)
  seed_fit <- stats::kmeans(
    X_diag,
    centers = selected_k,
    nstart = K_FINAL_NSTART,
    iter.max = 500
  )

  weighted_fit <- weighted_kmeans(
    X = X_weighted,
    weights = ab_weighted$Weight,
    centres = seed_fit$centers
  )

  if (!weighted_fit$converged) {
    warning(
      "Universal ", patch, " weighted palette did not converge within ",
      WEIGHTED_KMEANS_MAX_ITER, " iterations."
    )
  }

  # Palette coverage threshold is calibrated from balanced museum diagnostic
  # pixels. Thresholds are class-specific; sparse classes fall back to global.
  diag_class <- nearest_class(X_diag, weighted_fit$centres)
  diag_delta <- nearest_delta_ab(X_diag, weighted_fit$centres, diag_class)
  global_threshold <- as.numeric(stats::quantile(
    diag_delta, probs = OUTLIER_QUANTILE, na.rm = TRUE, names = FALSE, type = 8
  ))
  global_threshold <- max(global_threshold, 1e-8)

  thresholds <- rep(global_threshold, selected_k)
  threshold_source <- rep("global fallback", selected_k)
  for (k in seq_len(selected_k)) {
    dk <- diag_delta[diag_class == k]
    if (length(dk) >= MIN_CLASS_REFERENCE_N) {
      thresholds[k] <- max(
        as.numeric(stats::quantile(
          dk, probs = OUTLIER_QUANTILE, na.rm = TRUE, names = FALSE, type = 8
        )),
        1e-8
      )
      threshold_source[k] <- "class-specific balanced museum reference"
    }
  }

  # Display swatches are weighted means of original museum RGB pixels.
  compact[, Kmeans_Class := nearest_class(
    as.matrix(compact[, .(a_star, b_star)]),
    weighted_fit$centres
  )]
  palette_display <- compact[, .(
    R = round(weighted.mean(R_mean, Pixel_Weight)),
    G = round(weighted.mean(G_mean, Pixel_Weight)),
    B = round(weighted.mean(B_mean, Pixel_Weight)),
    Weighted_pixel_support = sum(Pixel_Weight)
  ), by = Kmeans_Class]

  centre_table <- data.table(
    Kmeans_Class = seq_len(selected_k),
    a_star = weighted_fit$centres[, 1],
    b_star = weighted_fit$centres[, 2]
  )

  palette <- merge(
    palette_display, centre_table,
    by = "Kmeans_Class", all = TRUE, sort = FALSE
  )
  palette[, Display_Luminance :=
            0.2126 * srgb_to_linear(R / 255) +
            0.7152 * srgb_to_linear(G / 255) +
            0.0722 * srgb_to_linear(B / 255)]
  palette[, `:=`(
    Class = sprintf("Class_%02d", Kmeans_Class),
    total = R + G + B,
    r = R / (R + G + B),
    g = G / (R + G + B),
    b = B / (R + G + B),
    Hex = grDevices::rgb(R, G, B, maxColorValue = 255)
  )]
  data.table::setorder(palette, Kmeans_Class)

  compact[, Nearest_Delta_ab := nearest_delta_ab(
    as.matrix(compact[, .(a_star, b_star)]),
    weighted_fit$centres,
    compact$Kmeans_Class
  )]
  compact[, Delta_ab_threshold := thresholds[Kmeans_Class]]
  compact[, Is_out_of_palette := Nearest_Delta_ab > Delta_ab_threshold]

  coverage_audit <- compact[, .(
    N_nonblack_museum_pixels = sum(Pixel_Count),
    N_out_of_palette_museum_pixels = sum(Pixel_Count[Is_out_of_palette]),
    Out_of_palette_fraction =
      sum(Pixel_Count[Is_out_of_palette]) / sum(Pixel_Count)
  ), by = Species]
  coverage_audit[, Coverage_flag :=
    ifelse(Out_of_palette_fraction > HIGH_OUT_OF_PALETTE_FRACTION,
           "REVIEW_REFERENCE_COVERAGE", "OK")]
  fwrite(
    coverage_audit,
    file.path(OUTDIR, "01_reference", patch,
              paste0("UNIVERSAL_", patch, "_museum_coverage_by_species.csv"))
  )

  threshold_table <- data.table(
    Kmeans_Class = seq_len(selected_k),
    Class = sprintf("Class_%02d", seq_len(selected_k)),
    Delta_ab_threshold = thresholds,
    Threshold_source = threshold_source,
    N_balanced_reference_pixels = tabulate(diag_class, nbins = selected_k)
  )

  palette_path <- file.path(
    OUTDIR, "01_reference", patch,
    paste0("UNIVERSAL_", patch, "_PALETTE_K", selected_k, ".csv")
  )
  threshold_path <- file.path(
    OUTDIR, "01_reference", patch,
    paste0("UNIVERSAL_", patch, "_OUT_OF_PALETTE_THRESHOLDS.csv")
  )
  fwrite(palette, palette_path)
  fwrite(threshold_table, threshold_path)
  fwrite(references, file.path(
    OUTDIR, "01_reference", patch,
    paste0("UNIVERSAL_", patch, "_museum_reference_by_specimen.csv")
  ))

  # Species-level balance audit: each species must have equal total fitting
  # weight, regardless of its museum specimen count or ROI pixel count.
  species_weight_audit <- compact[, .(
    Total_palette_weight = sum(Pixel_Weight),
    N_specimens = data.table::uniqueN(Specimen),
    N_nonblack_pixels = sum(Pixel_Count)
  ), by = Species]
  fwrite(
    species_weight_audit,
    file.path(OUTDIR, "01_reference", patch,
              paste0("UNIVERSAL_", patch, "_species_weight_audit.csv"))
  )

  palette_plot <- as.data.frame(palette)
  palette_plot$Class <- factor(
    palette_plot$Class,
    levels = palette_plot$Class[order(palette_plot$Display_Luminance)]
  )
  p_palette <- ggplot(palette_plot, aes(Class, 1, fill = Class)) +
    geom_tile(width = 0.92, height = 0.8) +
    scale_fill_manual(values = setNames(palette_plot$Hex, palette_plot$Class)) +
    theme_void(base_size = 14) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"),
      legend.position = "none",
      plot.title = element_text(face = "bold")
    ) +
    labs(
      title = paste0("Universal ", patch, " museum-derived palette (K = ", selected_k, ")"),
      subtitle = "Pooled across species; equal total weight per species and per specimen"
    )

  ggsave(
    file.path(OUTDIR, "05_plots/reference", patch,
              paste0("UNIVERSAL_", patch, "_palette_K", selected_k, ".png")),
    p_palette, width = max(10, selected_k * 0.35), height = 4.5,
    dpi = DPI, bg = "white"
  )

read_rgb_image <- function(path) {
  ext <- tolower(tools::file_ext(path))
  img <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported image format: ", path)
  )

  if (length(dim(img)) != 3L || dim(img)[3] < 3L) {
    stop("RGB image must have at least three channels: ", path)
  }

  mx <- max(img, na.rm = TRUE)
  if (mx > 1) img <- img / if (mx <= 255) 255 else 65535

  alpha <- if (dim(img)[3] >= 4L) {
    img[, , 4]
  } else {
    matrix(1, nrow = dim(img)[1], ncol = dim(img)[2])
  }

  list(rgb = img[, , 1:3, drop = FALSE], alpha = alpha)
}

read_mask_image <- function(path) {
  m <- png::readPNG(path)
  if (length(dim(m)) == 2L) return(m)
  if (length(dim(m)) != 3L) stop("Unexpected mask dimensions: ", path)

  channels <- dim(m)[3]
  if (channels == 1L) {
    return(m[, , 1])
  }
  if (channels == 2L) {
    return(m[, , 1] * m[, , 2])
  }
  intensity <- (m[, , 1] + m[, , 2] + m[, , 3]) / 3
  if (channels >= 4L) intensity <- intensity * m[, , 4]
  intensity
}

normalise_photo_id <- function(path) {
  id <- tools::file_path_sans_ext(basename(path))
  sub("_RGB$", "", id, ignore.case = TRUE)
}

get_group_info <- function(photo_id) {
  id <- toupper(photo_id)
  if (grepl("^SPG", id)) {
    return(data.frame(Group = "SPG", Gap = "Palaghat", Side = "South"))
  }
  if (grepl("^NPG", id)) {
    return(data.frame(Group = "NPG", Gap = "Palaghat", Side = "North"))
  }
  if (grepl("^SGO", id)) {
    return(data.frame(Group = "SGO", Gap = "Goa", Side = "South"))
  }
  if (grepl("^NGO", id)) {
    return(data.frame(Group = "NGO", Gap = "Goa", Side = "North"))
  }
  NULL
}

build_species_manifest <- function(species_dir) {
  species <- basename(species_dir)
  citizen_root <- file.path(species_dir, CITIZEN_SUBDIR)
  if (!dir.exists(citizen_root)) return(data.frame())

  folders <- c(
    Palaghat = file.path(citizen_root, PALAGHAT_SUBDIR),
    Goa = file.path(citizen_root, GOA_SUBDIR)
  )

  rows <- list()
  for (gap_folder_name in names(folders)) {
    folder <- folders[[gap_folder_name]]
    if (!dir.exists(folder)) next

    files <- list.files(
      folder,
      pattern = IMAGE_PATTERN,
      full.names = TRUE,
      ignore.case = TRUE
    )
    files <- files[!grepl("_(DORSAL|VENTRAL)_MASK\\.png$",
                          basename(files), ignore.case = TRUE)]

    for (f in files) {
      photo_id <- normalise_photo_id(f)
      info <- get_group_info(photo_id)

      if (is.null(info)) {
        rows[[length(rows) + 1L]] <- data.frame(
          Species = species,
          Photo_ID = photo_id,
          Gap = gap_folder_name,
          Group = NA_character_,
          Side = NA_character_,
          Image_File = f,
          Dorsal_Mask = file.path(folder, "DORSAL_MASKS",
                                  paste0(photo_id, "_DORSAL_MASK.png")),
          Ventral_Mask = file.path(folder, "VENTRAL_MASKS",
                                   paste0(photo_id, "_VENTRAL_MASK.png")),
          stringsAsFactors = FALSE
        )
      } else {
        rows[[length(rows) + 1L]] <- data.frame(
          Species = species,
          Photo_ID = photo_id,
          Gap = info$Gap,
          Group = info$Group,
          Side = info$Side,
          Image_File = f,
          Dorsal_Mask = file.path(folder, "DORSAL_MASKS",
                                  paste0(photo_id, "_DORSAL_MASK.png")),
          Ventral_Mask = file.path(folder, "VENTRAL_MASKS",
                                   paste0(photo_id, "_VENTRAL_MASK.png")),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (!length(rows)) return(data.frame())
  bind_rows(rows)
}

manifest <- bind_rows(lapply(species_dirs, build_species_manifest))
if (!nrow(manifest)) stop("No citizen-science images found under the species folders.")

manifest$Dorsal_Mask_Exists <- file.exists(manifest$Dorsal_Mask)
manifest$Ventral_Mask_Exists <- file.exists(manifest$Ventral_Mask)

duplicate_keys <- manifest %>%
  filter(!is.na(Group)) %>%
  count(Species, Photo_ID, name = "N_files") %>%
  filter(N_files > 1L)

if (nrow(duplicate_keys)) {
  write.csv(
    duplicate_keys,
    file.path(OUTDIR, "00_manifests", "duplicate_species_photo_ids.csv"),
    row.names = FALSE
  )
  stop(
    "Duplicate photo IDs were found within species folders. ",
    "Resolve them before analysis; see duplicate_species_photo_ids.csv."
  )
}

write.csv(
  manifest,
  file.path(OUTDIR, "00_manifests", "citizen_photo_mask_manifest.csv"),
  row.names = FALSE
)

# ----------------------- MAP ONE PHOTO TO UNIVERSAL PALETTE ------------------

map_one_photo <- function(image_file, mask_file, photo_id, species,
                          group, gap, side, patch, palette_obj) {
  message("Mapping ", species, " / ", photo_id, " / ", patch)

  img <- read_rgb_image(image_file)
  mask <- read_mask_image(mask_file)

  if (!identical(as.integer(dim(mask)), as.integer(dim(img$rgb)[1:2]))) {
    stop("RGB/mask dimensions differ for ", species, " / ", photo_id, " / ", patch)
  }

  keep <- is.finite(mask) & mask >= MASK_THRESHOLD &
    is.finite(img$alpha) & img$alpha > 0.5

  if (!any(keep)) stop("Mask contains no selected foreground pixels: ", mask_file)

  dat <- data.frame(
    R = as.numeric(img$rgb[, , 1][keep]),
    G = as.numeric(img$rgb[, , 2][keep]),
    B = as.numeric(img$rgb[, , 3][keep])
  )

  valid <- is.finite(dat$R) & is.finite(dat$G) & is.finite(dat$B) &
    dat$R >= 0 & dat$R <= 1 &
    dat$G >= 0 & dat$G <= 1 &
    dat$B >= 0 & dat$B <= 1
  dat <- dat[valid, , drop = FALSE]
  if (!nrow(dat)) stop("No valid RGB pixels remain.")

  lab <- rgb01_to_lab(as.matrix(dat[, c("R", "G", "B")]))
  dat$L_star <- lab[, "L_star"]
  dat$a_star <- lab[, "a_star"]
  dat$b_star <- lab[, "b_star"]
  dat$RGB_total <- dat$R + dat$G + dat$B

  # Exact black is excluded from the chromatic class composition, as in the
  # previous pipeline. It is not treated as an out-of-palette colour.
  colour_dat <- dat[dat$RGB_total > 0, , drop = FALSE]
  if (!nrow(colour_dat)) stop("All selected pixels are exact black.")

  X <- as.matrix(colour_dat[, c("a_star", "b_star")])
  nearest <- nearest_class(X, palette_obj$centres)
  delta_ab <- nearest_delta_ab(X, palette_obj$centres, nearest)

  pixel_threshold <- palette_obj$thresholds[nearest]
  is_outside <- delta_ab > pixel_threshold

  # OUT_OF_PALETTE pixels are allocated to fixed hue-angle sectors in the
  # CIELAB a*b* plane. Angle 0 degrees is +a* (red), 90 is +b* (yellow),
  # 180 is -a* (green), and 270 is -b* (blue). The eight sectors are identical
  # for every species and both sides of each gap. Low-chroma pixels use neutral.
  final_component <- nearest
  chroma_ab <- sqrt(X[, 1]^2 + X[, 2]^2)
  hue_degrees <- (atan2(X[, 2], X[, 1]) * 180 / pi + 360) %% 360
  oop_sector <- integer(nrow(X))
  low_chroma_oop <- is_outside & chroma_ab < OOP_MIN_CHROMA_AB
  oop_sector[low_chroma_oop] <- 1L
  directional_oop <- is_outside & !low_chroma_oop
  # Rotate the angle by half a sector so sector 1 is centred on the red axis.
  oop_sector[directional_oop] <- 1L +
    floor(((hue_degrees[directional_oop] + 22.5) %% 360) / 45) + 1L
  # Sector indices 2..9 correspond to the eight chromatic sectors.
  final_component[is_outside] <- palette_obj$K + oop_sector[is_outside]

  n_components <- palette_obj$K + length(OOP_COMPONENT_NAMES)
  class_counts <- tabulate(final_component, nbins = n_components)
  proportions <- class_counts / sum(class_counts)

  nearest_centres <- palette_obj$centres[nearest, , drop = FALSE]
  residual_a <- X[, 1] - nearest_centres[, 1]
  residual_b <- X[, 2] - nearest_centres[, 2]

  out <- data.frame(
    Species = species,
    Photo_ID = photo_id,
    Sample_ID = paste(species, photo_id, sep = "__"),
    Group = group,
    Gap = gap,
    Side = side,
    Patch = patch,
    Image_File = image_file,
    Mask_File = mask_file,
    N_masked_pixels = nrow(dat),
    N_exact_black_pixels = sum(dat$RGB_total == 0),
    N_nonblack_colour_pixels = nrow(colour_dat),
    N_out_of_palette_pixels = sum(is_outside),
    Out_of_palette_fraction = mean(is_outside),
    Mean_nearest_Delta_ab = mean(delta_ab),
    Median_nearest_Delta_ab = median(delta_ab),
    Mean_outside_Delta_ab = if (any(is_outside)) mean(delta_ab[is_outside]) else NA_real_,
    Median_outside_Delta_ab = if (any(is_outside)) median(delta_ab[is_outside]) else NA_real_,
    Mean_outside_residual_a = if (any(is_outside)) mean(residual_a[is_outside]) else NA_real_,
    Mean_outside_residual_b = if (any(is_outside)) mean(residual_b[is_outside]) else NA_real_,
    Median_outside_residual_a = if (any(is_outside)) median(residual_a[is_outside]) else NA_real_,
    Median_outside_residual_b = if (any(is_outside)) median(residual_b[is_outside]) else NA_real_,
    Mean_abs_outside_residual_a = if (any(is_outside)) mean(abs(residual_a[is_outside])) else NA_real_,
    Mean_abs_outside_residual_b = if (any(is_outside)) mean(abs(residual_b[is_outside])) else NA_real_,
    Median_outside_chroma_ab = if (any(is_outside)) median(chroma_ab[is_outside]) else NA_real_,
    Median_L_star = median(dat$L_star, na.rm = TRUE),
    Median_a_star = median(dat$a_star, na.rm = TRUE),
    Median_b_star = median(dat$b_star, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  names(proportions) <- palette_obj$class_cols
  proportion_frame <- as.data.frame(
    t(proportions),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  out <- cbind(out, proportion_frame)
  out
}


patch_palettes <- list(
  DORSAL = palette_dorsal,
  VENTRAL = palette_ventral
)

composition_by_patch <- list()
mapping_log <- list()


  for (i in seq_len(nrow(manifest))) {
    row <- manifest[i, , drop = FALSE]

    if (is.na(row$Group)) {
      mapping_log[[length(mapping_log) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "SKIPPED",
        Message = "Filename does not start with SPG, NPG, SGO or NGO.",
        stringsAsFactors = FALSE
      )
      next
    }

    mask_path <- row[[mask_col]][1]
    if (!file.exists(mask_path)) {
      mapping_log[[length(mapping_log) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "SKIPPED",
        Message = paste("No", patch, "mask found; not imputed."),
        stringsAsFactors = FALSE
      )
      next
    }

    result <- tryCatch(
      map_one_photo(
        image_file = row$Image_File[1],
        mask_file = mask_path,
        photo_id = row$Photo_ID[1],
        species = row$Species[1],
        group = row$Group[1],
        gap = row$Gap[1],
        side = row$Side[1],
        patch = patch,
        palette_obj = palette_obj
      ),
      error = function(e) e
    )

    if (inherits(result, "error")) {
      mapping_log[[length(mapping_log) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "ERROR",
        Message = conditionMessage(result),
        stringsAsFactors = FALSE
      )
      warning("Mapping failed for ", row$Species, " / ", row$Photo_ID,
              " / ", patch, ": ", conditionMessage(result))
    } else {
      rows_out[[length(rows_out) + 1L]] <- result
      mapping_log[[length(mapping_log) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "OK",
        Message = "Mapped with universal patch palette.",
        stringsAsFactors = FALSE
      )
    }

    if (i %% 10L == 0L) invisible(gc())
  }

  if (!length(rows_out)) {
    warning("No citizen photographs were successfully mapped for ", patch, ".")
    composition_by_patch[[patch]] <- data.frame()
  } else {
    composition_by_patch[[patch]] <- bind_rows(rows_out)
  }

  if (nrow(composition_by_patch[[patch]])) {
    fwrite(
      as.data.table(composition_by_patch[[patch]]),
      file.path(OUTDIR, "02_mapping", patch,
                paste0("ALL_SPECIES_", patch, "_universal_palette_compositions.csv"))
    )
  }
}

mapping_log_df <- bind_rows(mapping_log)
write.csv(
  mapping_log_df,
  file.path(OUTDIR, "02_mapping", "citizen_mapping_processing_log.csv"),
  row.names = FALSE
)

composition_dorsal <- composition_by_patch$DORSAL
composition_ventral <- composition_by_patch$VENTRAL

if (!nrow(composition_dorsal)) stop("No dorsal citizen photographs were successfully mapped.")
if (!nrow(composition_ventral)) {
  stop("No ventral citizen photographs were successfully mapped. Check ventral masks and museum input.")
}

# Per-photo and population-level coverage summaries make it easy to detect
# taxa whose citizen colours are poorly represented by the pooled reference.
for (patch in c("DORSAL", "VENTRAL")) {
  comp <- composition_by_patch[[patch]]
  if (!nrow(comp)) next

  coverage_summary <- comp %>%
    group_by(Species, Gap, Group) %>%
    summarise(
      N_photos = n(),
      Mean_out_of_palette_fraction = mean(Out_of_palette_fraction, na.rm = TRUE),
      Median_out_of_palette_fraction = median(Out_of_palette_fraction, na.rm = TRUE),
      Max_photo_out_of_palette_fraction = max(Out_of_palette_fraction, na.rm = TRUE),
      Mean_nearest_Delta_ab = mean(Mean_nearest_Delta_ab, na.rm = TRUE),
      Mean_outside_Delta_ab = mean(Mean_outside_Delta_ab, na.rm = TRUE),
      Coverage_flag = ifelse(
        Mean_out_of_palette_fraction > HIGH_OUT_OF_PALETTE_FRACTION,
        "REVIEW_REFERENCE_COVERAGE", "OK"
      ),
      .groups = "drop"
    )

  write.csv(
    coverage_summary,
    file.path(OUTDIR, "02_mapping", patch,
              paste0(patch, "_out_of_palette_coverage_summary.csv")),
    row.names = FALSE
  )
}



make_clr <- function(composition, class_cols) {
  P <- as.matrix(composition[, class_cols, drop = FALSE])
  storage.mode(P) <- "double"

  if (any(!is.finite(P)) || any(P < 0)) {
    stop("Composition table contains non-finite or negative class proportions.")
  }

  P <- P + EPS
  P <- P / rowSums(P)
  logP <- log(P)
  CLR <- logP - rowMeans(logP)

  rownames(CLR) <- composition$Sample_ID
  CLR
}

distance_pairs <- list(
  Palaghat = c("NPG", "SPG"),
  Goa = c("NGO", "SGO")
)

calculate_species_gap_distances <- function(clr_matrix, metadata, patch_label) {
  distance_rows <- list()
  contribution_rows <- list()

  species_present <- sort(unique(metadata$Species))

  for (sp in species_present) {
    for (gap_name in names(distance_pairs)) {
      pair <- distance_pairs[[gap_name]]
      d <- metadata$Gap == gap_name & metadata$Species == sp
      i1 <- which(d & metadata$Group == pair[1])
      i2 <- which(d & metadata$Group == pair[2])

      if (length(i1) == 0L || length(i2) == 0L) {
        distance_rows[[length(distance_rows) + 1L]] <- data.frame(
          Species = sp, Patch = patch_label, Gap = gap_name,
          Group1 = pair[1], Group2 = pair[2],
          N1 = length(i1), N2 = length(i2),
          Aitchison_centroid_distance = NA_real_,
          Status = "Missing one or both population samples",
          stringsAsFactors = FALSE
        )
        next
      }

      c1 <- colMeans(clr_matrix[i1, , drop = FALSE])
      c2 <- colMeans(clr_matrix[i2, , drop = FALSE])
      delta <- c1 - c2
      d_a <- sqrt(sum(delta^2))

      distance_rows[[length(distance_rows) + 1L]] <- data.frame(
        Species = sp, Patch = patch_label, Gap = gap_name,
        Group1 = pair[1], Group2 = pair[2],
        N1 = length(i1), N2 = length(i2),
        Aitchison_centroid_distance = d_a,
        Status = "OK",
        stringsAsFactors = FALSE
      )

      sq <- delta^2
      contribution_rows[[length(contribution_rows) + 1L]] <- data.frame(
        Species = sp, Patch = patch_label, Gap = gap_name,
        Comparison = paste(pair, collapse = " vs "),
        Component = names(delta),
        Delta_CLR = as.numeric(delta),
        Squared_Difference = as.numeric(sq),
        Contribution_percent = if (sum(sq) > 0) 100 * as.numeric(sq) / sum(sq) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    distances = bind_rows(distance_rows),
    contributions = bind_rows(contribution_rows)
  )
}

metadata_d <- composition_dorsal %>%
  select(Species, Photo_ID, Sample_ID, Group, Gap, Side)
clr_d <- make_clr(composition_dorsal, palette_dorsal$class_cols)

metadata_v <- composition_ventral %>%
  select(Species, Photo_ID, Sample_ID, Group, Gap, Side)
clr_v <- make_clr(composition_ventral, palette_ventral$class_cols)

res_d <- calculate_species_gap_distances(clr_d, metadata_d, "DORSAL")
res_v <- calculate_species_gap_distances(clr_v, metadata_v, "VENTRAL")

fwrite(
  as.data.table(res_d$distances),
  file.path(OUTDIR, "03_statistics/DORSAL",
            "DORSAL_Aitchison_distances_by_species_and_gap.csv")
)
fwrite(
  as.data.table(res_v$distances),
  file.path(OUTDIR, "03_statistics/VENTRAL",
            "VENTRAL_Aitchison_distances_by_species_and_gap.csv")
)
fwrite(
  as.data.table(res_d$contributions),
  file.path(OUTDIR, "04_class_interpretation/DORSAL",
            "DORSAL_Aitchison_class_contributions_by_species.csv")
)
fwrite(
  as.data.table(res_v$contributions),
  file.path(OUTDIR, "04_class_interpretation/VENTRAL",
            "VENTRAL_Aitchison_class_contributions_by_species.csv")
)


build_patch_population_centroids <- function(clr_matrix, metadata, patch_label) {
  key_table <- unique(metadata[, c("Species", "Gap", "Group"), drop = FALSE])
  centroid_rows <- vector("list", nrow(key_table))
  centroid_vectors <- vector("list", nrow(key_table))
  keep <- logical(nrow(key_table))

  for (i in seq_len(nrow(key_table))) {
    idx <- which(
      metadata$Species == key_table$Species[i] &
        metadata$Gap == key_table$Gap[i] &
        as.character(metadata$Group) == as.character(key_table$Group[i])
    )
    if (!length(idx)) next

    keep[i] <- TRUE
    side <- if (as.character(key_table$Group[i]) %in% c("SPG", "SGO")) "South" else "North"
    centroid_rows[[i]] <- data.frame(
      Species = as.character(key_table$Species[i]),
      Gap = as.character(key_table$Gap[i]),
      Group = as.character(key_table$Group[i]),
      Side = side,
      Patch = patch_label,
      N_photos = length(idx),
      stringsAsFactors = FALSE
    )
    centroid_vectors[[i]] <- colMeans(clr_matrix[idx, , drop = FALSE])
  }

  centroid_rows <- centroid_rows[keep]
  centroid_vectors <- centroid_vectors[keep]
  meta_out <- bind_rows(centroid_rows)
  mat_out <- do.call(rbind, centroid_vectors)
  rownames(mat_out) <- paste(meta_out$Species, meta_out$Gap, meta_out$Group, sep = "__")
  list(metadata = meta_out, clr = mat_out)
}

population_d <- build_patch_population_centroids(clr_d, metadata_d, "DORSAL")
population_v <- build_patch_population_centroids(clr_v, metadata_v, "VENTRAL")

population_key <- function(x) paste(x$Species, x$Gap, x$Group, sep = "__")
key_population_d <- population_key(population_d$metadata)
key_population_v <- population_key(population_v$metadata)
common_population_keys <- intersect(key_population_d, key_population_v)

if (!length(common_population_keys)) {
  stop("No species x gap x population cells have both dorsal and ventral citizen data.")
}

idx_population_d <- match(common_population_keys, key_population_d)
idx_population_v <- match(common_population_keys, key_population_v)
combined_population_meta <- population_d$metadata[idx_population_d, , drop = FALSE]
combined_population_meta$Dorsal_N_photos <- population_d$metadata$N_photos[idx_population_d]
combined_population_meta$Ventral_N_photos <- population_v$metadata$N_photos[idx_population_v]
combined_population_meta$N_photos <- NA_integer_  # not a matched-photo sample size

combined_population_clr <- cbind(
  sqrt(0.5) * population_d$clr[idx_population_d, , drop = FALSE],
  sqrt(0.5) * population_v$clr[idx_population_v, , drop = FALSE]
)
colnames(combined_population_clr) <- c(
  paste0("D_", colnames(population_d$clr)),
  paste0("V_", colnames(population_v$clr))
)
rownames(combined_population_clr) <- common_population_keys

fwrite(
  as.data.table(cbind(combined_population_meta, as.data.frame(combined_population_clr))),
  file.path(OUTDIR, "03_statistics/COMBINED",
            "COMBINED_population_centroid_CLR_coordinates.csv")
)

# Species x gap eligibility audit. A species contributes to a combined gap
# comparison only when BOTH dorsal and ventral have data for BOTH populations.
all_species_for_combined <- sort(unique(c(metadata_d$Species, metadata_v$Species)))
eligibility_rows <- list()
for (sp in all_species_for_combined) {
  for (gap_name in names(distance_pairs)) {
    pair <- distance_pairs[[gap_name]]
    count_cell <- function(meta, grp) {
      z <- meta[meta$Species == sp & meta$Gap == gap_name & as.character(meta$Group) == grp, , drop = FALSE]
      if (!nrow(z)) 0L else as.integer(z$N_photos[1])
    }
    d1 <- count_cell(population_d$metadata, pair[1])
    d2 <- count_cell(population_d$metadata, pair[2])
    v1 <- count_cell(population_v$metadata, pair[1])
    v2 <- count_cell(population_v$metadata, pair[2])
    eligible <- d1 > 0L && d2 > 0L && v1 > 0L && v2 > 0L
    eligibility_rows[[length(eligibility_rows) + 1L]] <- data.frame(
      Species = sp, Gap = gap_name,
      Group1 = pair[1], Group2 = pair[2],
      Dorsal_N_photos_Group1 = d1, Dorsal_N_photos_Group2 = d2,
      Ventral_N_photos_Group1 = v1, Ventral_N_photos_Group2 = v2,
      Eligible_for_combined_distance = eligible,
      Status = if (eligible) "OK" else "Missing one or more patch x population cells",
      stringsAsFactors = FALSE
    )
  }
}
combined_eligibility <- bind_rows(eligibility_rows)
write.csv(
  combined_eligibility,
  file.path(OUTDIR, "03_statistics/COMBINED",
            "COMBINED_species_gap_eligibility_audit.csv"),
  row.names = FALSE
)

calculate_combined_population_distances <- function() {
  distance_rows <- list()
  contribution_rows <- list()

  for (sp in all_species_for_combined) {
    for (gap_name in names(distance_pairs)) {
      pair <- distance_pairs[[gap_name]]
      get_row <- function(meta, grp) {
        which(meta$Species == sp & meta$Gap == gap_name & as.character(meta$Group) == grp)
      }
      d1 <- get_row(population_d$metadata, pair[1])
      d2 <- get_row(population_d$metadata, pair[2])
      v1 <- get_row(population_v$metadata, pair[1])
      v2 <- get_row(population_v$metadata, pair[2])

      if (!length(d1) || !length(d2) || !length(v1) || !length(v2)) {
        elig <- combined_eligibility %>% filter(Species == sp, Gap == gap_name)
        distance_rows[[length(distance_rows) + 1L]] <- data.frame(
          Species = sp, Patch = "COMBINED", Gap = gap_name,
          Group1 = pair[1], Group2 = pair[2],
          Dorsal_N1 = if (length(d1)) population_d$metadata$N_photos[d1] else 0L,
          Dorsal_N2 = if (length(d2)) population_d$metadata$N_photos[d2] else 0L,
          Ventral_N1 = if (length(v1)) population_v$metadata$N_photos[v1] else 0L,
          Ventral_N2 = if (length(v2)) population_v$metadata$N_photos[v2] else 0L,
          Dorsal_Aitchison_distance = NA_real_,
          Ventral_Aitchison_distance = NA_real_,
          Aitchison_centroid_distance = NA_real_,
          Status = "Missing one or more patch x population cells",
          Distance_basis = "population_centroid_combination",
          stringsAsFactors = FALSE
        )
        next
      }

      delta_d <- as.numeric(population_d$clr[d1, ] - population_d$clr[d2, ])
      delta_v <- as.numeric(population_v$clr[v1, ] - population_v$clr[v2, ])
      d_dist <- sqrt(sum(delta_d^2))
      v_dist <- sqrt(sum(delta_v^2))
      combined_delta <- c(sqrt(0.5) * delta_d, sqrt(0.5) * delta_v)
      combined_dist <- sqrt(sum(combined_delta^2))

      distance_rows[[length(distance_rows) + 1L]] <- data.frame(
        Species = sp, Patch = "COMBINED", Gap = gap_name,
        Group1 = pair[1], Group2 = pair[2],
        Dorsal_N1 = population_d$metadata$N_photos[d1],
        Dorsal_N2 = population_d$metadata$N_photos[d2],
        Ventral_N1 = population_v$metadata$N_photos[v1],
        Ventral_N2 = population_v$metadata$N_photos[v2],
        Dorsal_Aitchison_distance = d_dist,
        Ventral_Aitchison_distance = v_dist,
        Aitchison_centroid_distance = combined_dist,
        Status = "OK",
        Distance_basis = "population_centroid_combination",
        stringsAsFactors = FALSE
      )

      component_names <- c(
        paste0("D_", colnames(population_d$clr)),
        paste0("V_", colnames(population_v$clr))
      )
      sq <- combined_delta^2
      contribution_rows[[length(contribution_rows) + 1L]] <- data.frame(
        Species = sp, Patch = "COMBINED", Gap = gap_name,
        Comparison = paste(pair, collapse = " vs "),
        Component = component_names,
        Delta_CLR_weighted = combined_delta,
        Squared_Difference_weighted = sq,
        Contribution_percent = if (sum(sq) > 0) 100 * sq / sum(sq) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  list(
    distances = bind_rows(distance_rows),
    contributions = bind_rows(contribution_rows)
  )
}

res_c <- calculate_combined_population_distances()
fwrite(
  as.data.table(res_c$distances),
  file.path(OUTDIR, "03_statistics/COMBINED",
            "COMBINED_Aitchison_distances_by_species_and_gap.csv")
)
fwrite(
  as.data.table(res_c$contributions),
  file.path(OUTDIR, "04_class_interpretation",
            "COMBINED_Aitchison_component_contributions_by_species.csv")
)

# Retain an exact-photo overlap audit as a secondary diagnostic only. It is NOT
# used to determine the main combined species count or the main combined metric.
key_d <- paste(metadata_d$Species, metadata_d$Photo_ID, sep = "__")
key_v <- paste(metadata_v$Species, metadata_v$Photo_ID, sep = "__")
paired_keys <- unique(key_d[key_d %in% key_v])
matched_overlap <- data.frame(
  Sample_ID = paired_keys,
  stringsAsFactors = FALSE
)
if (length(paired_keys)) {
  matched_overlap$Species <- sub("__.*$", "", paired_keys)
  matched_overlap$Photo_ID <- sub("^.*__", "", paired_keys)
}
write.csv(
  matched_overlap,
  file.path(OUTDIR, "03_statistics/COMBINED",
            "COMBINED_exact_dorsal_ventral_photo_overlap_secondary_audit.csv"),
  row.names = FALSE
)


all_species_distances <- bind_rows(
  res_d$distances,
  res_v$distances,
  res_c$distances
)

fwrite(
  as.data.table(all_species_distances),
  file.path(OUTDIR, "03_statistics/CROSS_SPECIES",
            "ALL_SPECIES_gap_side_Aitchison_distances.csv")
)

# This table contains one comparable distance per species x patch x gap,
# calculated from that species' population centroids in the SAME universal
# palette space. No distance is substituted for structurally missing ventral data.
distance_plot_data <- all_species_distances %>%
  filter(Status == "OK", is.finite(Aitchison_centroid_distance))

if (nrow(distance_plot_data)) {
  for (patch in unique(distance_plot_data$Patch)) {
    dpatch <- distance_plot_data %>% filter(Patch == patch)
    p <- ggplot(
      dpatch,
      aes(x = reorder(Species, Aitchison_centroid_distance),
          y = Aitchison_centroid_distance, colour = Gap)
    ) +
      geom_point(size = 3, position = position_dodge(width = 0.45)) +
      coord_flip() +
      facet_wrap(~Gap, scales = "free_y") +
      theme_classic(base_size = 14) +
      labs(
        title = paste("Cross-species", patch, "Aitchison distances"),
        subtitle = "North–south population centroid distances in the universal palette CLR space",
        x = "Species folder code",
        y = "Aitchison centroid distance",
        colour = "Gap"
      )

    ggsave(
      file.path(OUTDIR, "05_plots/cross_species",
                paste0("CROSS_SPECIES_", patch, "_Aitchison_distances.png")),
      p, width = 10, height = 7.5, dpi = DPI, bg = "white"
    )
  }
}


ellipse_estimable <- function(scores_group) {
  if (nrow(scores_group) < 4L) return(FALSE)
  xy <- as.matrix(scores_group[, c("Axis1", "Axis2"), drop = FALSE])
  if (any(!is.finite(xy))) return(FALSE)
  cv <- tryCatch(stats::cov(xy), error = function(e) NULL)
  if (is.null(cv) || any(!is.finite(cv))) return(FALSE)
  qr(cv)$rank == 2L
}

plot_pair_ordination <- function(scores, method, species, patch, gap_name,
                                 distance_value, variance_text = NULL,
                                 stress_value = NULL) {
  groups <- unique(as.character(scores$Group))
  centroids <- scores %>%
    group_by(Group) %>%
    summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")

  line <- data.frame(
    x = centroids$Axis1[1],
    y = centroids$Axis2[1],
    xend = centroids$Axis1[2],
    yend = centroids$Axis2[2],
    xmid = mean(centroids$Axis1),
    ymid = mean(centroids$Axis2),
    label = sprintf("Aitchison = %.3f", distance_value)
  )

  ellipse_rows <- lapply(split(scores, scores$Group), function(z) {
    if (ellipse_estimable(z)) z else NULL
  })
  ellipse_data <- bind_rows(ellipse_rows)

  p <- ggplot()
  if (nrow(ellipse_data)) {
    p <- p + stat_ellipse(
      data = ellipse_data,
      aes(Axis1, Axis2, colour = Group, group = Group),
      type = "t", level = ELLIPSE_LEVEL, linewidth = 0.7
    )
  }

  p <- p +
    geom_point(
      data = scores,
      aes(Axis1, Axis2, colour = Group),
      size = 2.7, alpha = 0.8
    ) +
    geom_segment(
      data = line,
      aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, colour = "black", linewidth = 0.9
    ) +
    geom_label(
      data = line,
      aes(x = xmid, y = ymid, label = label),
      inherit.aes = FALSE, size = 3.2, fill = "white"
    ) +
    geom_point(
      data = centroids,
      aes(Axis1, Axis2, colour = Group),
      shape = 24, fill = "white", size = 5.2, stroke = 1.3
    ) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    theme_classic(base_size = 15) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    ) +
    labs(
      title = paste(species, patch, gap_name, method),
      subtitle = paste(
        c(
          "Triangles are CLR-group centroids; the labelled distance is calculated in full CLR space.",
          if (!is.null(variance_text)) variance_text,
          if (!is.null(stress_value)) paste("NMDS stress =", round(stress_value, 4))
        ),
        collapse = " | "
      ),
      x = if (method == "PCA") "PC1" else "NMDS1",
      y = if (method == "PCA") "PC2" else "NMDS2",
      colour = "Population"
    )

  out_dir <- file.path(OUTDIR, "05_plots/ordinations", patch, species)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(
    out_dir,
    paste0(species, "_", patch, "_", gap_name, "_", method, ".png")
  )
  ggsave(out_file, p, width = 8.5, height = 7, dpi = DPI, bg = "white")
  invisible(p)
}

run_species_gap_ordinations <- function(clr_matrix, metadata, dataset_label) {
  score_rows <- list()
  summary_rows <- list()

  for (sp in sort(unique(metadata$Species))) {
    for (gap_name in names(distance_pairs)) {
      pair <- distance_pairs[[gap_name]]
      idx <- which(
        metadata$Species == sp &
          metadata$Gap == gap_name &
          metadata$Group %in% pair
      )
      if (length(idx) < 4L) next

      submeta <- metadata[idx, , drop = FALSE]
      groups_present <- unique(as.character(submeta$Group))
      if (!all(pair %in% groups_present)) next

      i1 <- which(submeta$Group == pair[1])
      i2 <- which(submeta$Group == pair[2])
      if (!length(i1) || !length(i2)) next

      centroid1 <- colMeans(clr_matrix[idx[i1], , drop = FALSE])
      centroid2 <- colMeans(clr_matrix[idx[i2], , drop = FALSE])
      full_distance <- sqrt(sum((centroid1 - centroid2)^2))

      # PCA is fitted independently for each species x gap comparison.
      pca_fit <- tryCatch(
        stats::prcomp(clr_matrix[idx, , drop = FALSE], center = TRUE, scale. = FALSE),
        error = function(e) NULL
      )

      pca_status <- "NOT_RUN"
      if (!is.null(pca_fit) && ncol(pca_fit$x) >= 2L &&
          all(is.finite(pca_fit$sdev[1:2])) && pca_fit$sdev[2] > 0) {
        pca_scores <- data.frame(
          Species = sp,
          Photo_ID = submeta$Photo_ID,
          Group = factor(submeta$Group, levels = pair),
          Axis1 = pca_fit$x[, 1],
          Axis2 = pca_fit$x[, 2],
          Method = "PCA",
          Dataset = dataset_label,
          Gap = gap_name,
          stringsAsFactors = FALSE
        )
        variance <- 100 * pca_fit$sdev^2 / sum(pca_fit$sdev^2)
        plot_pair_ordination(
          pca_scores, "PCA", sp, dataset_label, gap_name,
          full_distance,
          variance_text = paste0(
            "PC1 = ", round(variance[1], 1), "%; PC2 = ",
            round(variance[2], 1), "%"
          )
        )
        score_rows[[length(score_rows) + 1L]] <- pca_scores
        pca_status <- "OK"
      } else {
        variance <- c(NA_real_, NA_real_)
      }

      # NMDS uses Euclidean distance in the full CLR space (Aitchison distance).
      nmds_fit <- tryCatch(
        vegan::metaMDS(
          stats::dist(clr_matrix[idx, , drop = FALSE]),
          k = 2,
          trymax = 100,
          autotransform = FALSE,
          trace = FALSE,
          wascores = FALSE
        ),
        error = function(e) NULL
      )

      nmds_status <- "FAILED_OR_NOT_ESTIMABLE"
      stress_value <- NA_real_
      if (!is.null(nmds_fit)) {
        nmds_xy <- as.data.frame(vegan::scores(nmds_fit, display = "sites"))
        if (ncol(nmds_xy) >= 2L) {
          nmds_scores <- data.frame(
            Species = sp,
            Photo_ID = submeta$Photo_ID,
            Group = factor(submeta$Group, levels = pair),
            Axis1 = nmds_xy[, 1],
            Axis2 = nmds_xy[, 2],
            Method = "NMDS",
            Dataset = dataset_label,
            Gap = gap_name,
            stringsAsFactors = FALSE
          )
          stress_value <- nmds_fit$stress
          plot_pair_ordination(
            nmds_scores, "NMDS", sp, dataset_label, gap_name,
            full_distance, stress_value = stress_value
          )
          score_rows[[length(score_rows) + 1L]] <- nmds_scores
          nmds_status <- "OK"
        }
      }

      summary_rows[[length(summary_rows) + 1L]] <- data.frame(
        Species = sp,
        Dataset = dataset_label,
        Gap = gap_name,
        Group1 = pair[1],
        Group2 = pair[2],
        N1 = length(i1),
        N2 = length(i2),
        Aitchison_centroid_distance = full_distance,
        PCA_status = pca_status,
        PCA_PC1_percent = variance[1],
        PCA_PC2_percent = variance[2],
        NMDS_status = nmds_status,
        NMDS_stress = stress_value,
        stringsAsFactors = FALSE
      )
    }
  }

  scores_all <- bind_rows(score_rows)
  summary_all <- bind_rows(summary_rows)

  if (nrow(scores_all)) {
    fwrite(
      as.data.table(scores_all),
      file.path(OUTDIR, "03_statistics",
                paste0(dataset_label, "_species_gap_PCA_NMDS_scores.csv"))
    )
  }

  list(scores = scores_all, summary = summary_all)
}

ordination_d <- run_species_gap_ordinations(clr_d, metadata_d, "DORSAL")
ordination_v <- run_species_gap_ordinations(clr_v, metadata_v, "VENTRAL")

# Master NMDS figures: each species x gap panel is an independent NMDS
# configuration. Panels have free axes because independent ordinations do not
# share a common coordinate system. Every estimable ellipse uses 85% confidence.
make_master_species_nmds <- function(ordination_obj, dataset_label, distance_table) {
  scores <- ordination_obj$scores %>% filter(Method == "NMDS")
  if (!nrow(scores)) {
    warning("No NMDS scores available for master plot: ", dataset_label)
    return(invisible(NULL))
  }

  scores$Species <- factor(scores$Species, levels = SPECIES_CODES)
  scores$Gap <- factor(scores$Gap, levels = c("Palaghat", "Goa"))
  scores$Group <- factor(scores$Group, levels = GROUP_ORDER)

  ellipse_list <- list()
  for (key in unique(interaction(scores$Species, scores$Gap, scores$Group, drop = TRUE))) {
    z <- scores[interaction(scores$Species, scores$Gap, scores$Group, drop = TRUE) == key, , drop = FALSE]
    if (ellipse_estimable(z)) ellipse_list[[length(ellipse_list) + 1L]] <- z
  }
  ellipse_data <- bind_rows(ellipse_list)

  centroids <- scores %>%
    group_by(Species, Gap, Group) %>%
    summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")

  line_rows <- list()
  for (key in unique(interaction(centroids$Species, centroids$Gap, drop = TRUE))) {
    z <- centroids[interaction(centroids$Species, centroids$Gap, drop = TRUE) == key, , drop = FALSE]
    pair <- if (as.character(z$Gap[1]) == "Palaghat") c("NPG", "SPG") else c("NGO", "SGO")
    a <- z[as.character(z$Group) == pair[1], , drop = FALSE]
    b <- z[as.character(z$Group) == pair[2], , drop = FALSE]
    if (nrow(a) != 1L || nrow(b) != 1L) next

    dd <- distance_table %>%
      filter(Species == as.character(z$Species[1]), Gap == as.character(z$Gap[1]), Status == "OK")
    dist_value <- if (nrow(dd)) dd$Aitchison_centroid_distance[1] else NA_real_
    line_rows[[length(line_rows) + 1L]] <- data.frame(
      Species = as.character(z$Species[1]), Gap = as.character(z$Gap[1]),
      x = a$Axis1, y = a$Axis2, xend = b$Axis1, yend = b$Axis2,
      xmid = mean(c(a$Axis1, b$Axis1)), ymid = mean(c(a$Axis2, b$Axis2)),
      Distance_label = if (is.finite(dist_value)) sprintf("A = %.2f", dist_value) else "A = NA",
      stringsAsFactors = FALSE
    )
  }
  line_data <- bind_rows(line_rows)
  if (!nrow(line_data)) {
    line_data <- data.frame(
      Species = character(), Gap = character(), x = numeric(), y = numeric(),
      xend = numeric(), yend = numeric(), xmid = numeric(), ymid = numeric(),
      Distance_label = character(), stringsAsFactors = FALSE
    )
  }
  line_data$Species <- factor(line_data$Species, levels = SPECIES_CODES)
  line_data$Gap <- factor(line_data$Gap, levels = c("Palaghat", "Goa"))

  p <- ggplot()
  if (nrow(ellipse_data)) {
    p <- p + stat_ellipse(
      data = ellipse_data,
      aes(Axis1, Axis2, colour = Group,
          group = interaction(Species, Gap, Group)),
      type = "t", level = ELLIPSE_LEVEL, linewidth = 0.55
    )
  }
  p <- p +
    geom_point(
      data = scores,
      aes(Axis1, Axis2, colour = Group),
      size = 1.5, alpha = 0.75
    ) +
    geom_segment(
      data = line_data,
      aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, colour = "grey25", linewidth = 0.45
    ) +
    geom_point(
      data = centroids,
      aes(Axis1, Axis2, colour = Group),
      shape = 24, fill = "white", size = 2.8, stroke = 0.8
    ) +
    geom_label(
      data = line_data,
      aes(x = xmid, y = ymid, label = Distance_label),
      inherit.aes = FALSE, size = 1.9, label.size = 0.1,
      label.padding = grid::unit(0.08, "lines"), fill = "white"
    ) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    facet_grid(Species ~ Gap, scales = "free", drop = FALSE) +
    theme_classic(base_size = 10) +
    theme(
      strip.text.y = element_text(angle = 0, face = "bold", size = 7),
      strip.text.x = element_text(face = "bold", size = 9),
      axis.text = element_text(size = 6),
      axis.title = element_text(size = 9),
      legend.position = "bottom",
      panel.spacing = grid::unit(0.35, "lines"),
      plot.title = element_text(face = "bold", size = 15)
    ) +
    labs(
      title = paste("Master NMDS ordinations —", dataset_label),
      subtitle = paste0(
        "Separate species × gap NMDS configurations; ellipses = ",
        round(ELLIPSE_LEVEL * 100),
        "% t-ellipses where estimable; triangles = group centroids; labels = full-space Aitchison distances"
      ),
      x = "NMDS1", y = "NMDS2", colour = "Population"
    )

  out_png <- file.path(OUTDIR, "05_plots/MASTER_NMDS",
                       paste0("MASTER_NMDS_", dataset_label, "_ALL_SPECIES.png"))
  out_pdf <- file.path(OUTDIR, "05_plots/MASTER_NMDS",
                       paste0("MASTER_NMDS_", dataset_label, "_ALL_SPECIES.pdf"))
  plot_height <- max(18, 1.55 * length(SPECIES_CODES))
  ggsave(out_png, p, width = 14, height = plot_height, dpi = 300, bg = "white")
  ggsave(out_pdf, p, width = 14, height = plot_height, bg = "white")

  ellipse_audit <- scores %>%
    group_by(Species, Gap, Group) %>%
    summarise(
      N_photos = n(),
      Ellipse_85_estimable = ellipse_estimable(data.frame(Axis1 = Axis1, Axis2 = Axis2)),
      .groups = "drop"
    )
  write.csv(
    ellipse_audit,
    file.path(OUTDIR, "03_statistics",
              paste0(dataset_label, "_master_NMDS_85pct_ellipse_audit.csv")),
    row.names = FALSE
  )
  invisible(p)
}

master_dorsal_nmds <- make_master_species_nmds(ordination_d, "DORSAL", res_d$distances)
master_ventral_nmds <- make_master_species_nmds(ordination_v, "VENTRAL", res_v$distances)

# Combined master NMDS is fitted to species x gap x population CLR centroids,
# not to photo-level paired data. This permits the 11 ventral-applicable species
# to contribute even when their dorsal/ventral citizen photos have different IDs.
# The ellipses describe among-species dispersion of population centroids, not
# within-population photo variation.
make_combined_centroid_master_nmds <- function(combined_clr, combined_meta, distance_table) {
  score_rows <- list()
  stress_rows <- list()
  link_rows <- list()

  for (gap_name in names(distance_pairs)) {
    pair <- distance_pairs[[gap_name]]
    idx <- which(combined_meta$Gap == gap_name & as.character(combined_meta$Group) %in% pair)
    if (length(idx) < 6L) next

    fit <- tryCatch(
      vegan::metaMDS(
        stats::dist(combined_clr[idx, , drop = FALSE]),
        k = 2, trymax = 200, autotransform = FALSE,
        trace = FALSE, wascores = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      warning("Combined population-centroid NMDS failed for ", gap_name)
      next
    }

    xy <- as.data.frame(vegan::scores(fit, display = "sites"))
    if (ncol(xy) < 2L) next
    score <- cbind(
      combined_meta[idx, c("Species", "Gap", "Group", "Dorsal_N_photos", "Ventral_N_photos"), drop = FALSE],
      Axis1 = xy[, 1], Axis2 = xy[, 2]
    )
    score$Gap <- as.character(score$Gap)
    score$Group <- factor(score$Group, levels = pair)
    score_rows[[length(score_rows) + 1L]] <- score
    stress_rows[[length(stress_rows) + 1L]] <- data.frame(
      Gap = gap_name, NMDS_stress = fit$stress,
      N_species_population_centroids = nrow(score),
      Species = length(unique(score$Species)),
      stringsAsFactors = FALSE
    )

    for (sp in unique(score$Species)) {
      z <- score[score$Species == sp, , drop = FALSE]
      a <- z[as.character(z$Group) == pair[1], , drop = FALSE]
      b <- z[as.character(z$Group) == pair[2], , drop = FALSE]
      if (nrow(a) != 1L || nrow(b) != 1L) next
      dd <- distance_table %>% filter(Species == sp, Gap == gap_name, Status == "OK")
      link_rows[[length(link_rows) + 1L]] <- data.frame(
        Species = sp, Gap = gap_name,
        x = a$Axis1, y = a$Axis2, xend = b$Axis1, yend = b$Axis2,
        xmid = mean(c(a$Axis1, b$Axis1)), ymid = mean(c(a$Axis2, b$Axis2)),
        Aitchison_distance = if (nrow(dd)) dd$Aitchison_centroid_distance[1] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }

  scores <- bind_rows(score_rows)
  links <- bind_rows(link_rows)
  if (!nrow(links)) {
    links <- data.frame(
      Species = character(), Gap = character(), x = numeric(), y = numeric(),
      xend = numeric(), yend = numeric(), xmid = numeric(), ymid = numeric(),
      Aitchison_distance = numeric(), stringsAsFactors = FALSE
    )
  }
  if (!nrow(scores)) {
    warning("No combined population-centroid NMDS scores were available.")
    return(list(scores = scores, stress = bind_rows(stress_rows)))
  }

  ellipse_list <- list()
  for (grp in unique(as.character(scores$Group))) {
    z <- scores[as.character(scores$Group) == grp, , drop = FALSE]
    if (ellipse_estimable(z)) ellipse_list[[length(ellipse_list) + 1L]] <- z
  }
  ellipse_data <- bind_rows(ellipse_list)
  group_centroids <- scores %>%
    group_by(Gap, Group) %>%
    summarise(Axis1 = mean(Axis1), Axis2 = mean(Axis2), .groups = "drop")

  p <- ggplot()
  if (nrow(ellipse_data)) {
    p <- p + stat_ellipse(
      data = ellipse_data,
      aes(Axis1, Axis2, colour = Group, group = Group),
      type = "t", level = ELLIPSE_LEVEL, linewidth = 0.8
    )
  }
  p <- p +
    geom_segment(
      data = links,
      aes(x = x, y = y, xend = xend, yend = yend),
      colour = "grey45", alpha = 0.65, linewidth = 0.45
    ) +
    geom_point(
      data = scores,
      aes(Axis1, Axis2, colour = Group),
      size = 2.5, alpha = 0.85
    ) +
    geom_text(
      data = scores,
      aes(Axis1, Axis2, label = Species, colour = Group),
      size = 2.5, vjust = -0.8, show.legend = FALSE, check_overlap = TRUE
    ) +
    geom_label(
      data = links,
      aes(x = xmid, y = ymid, label = sprintf("%.2f", Aitchison_distance)),
      inherit.aes = FALSE, size = 2.0, label.size = 0.1,
      label.padding = grid::unit(0.06, "lines"), fill = "white"
    ) +
    geom_point(
      data = group_centroids,
      aes(Axis1, Axis2, colour = Group),
      shape = 24, fill = "white", size = 5, stroke = 1.2
    ) +
    scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    facet_wrap(~Gap, scales = "free") +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "bottom",
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    ) +
    labs(
      title = "Combined dorsal–ventral NMDS of all eligible species",
      subtitle = paste0(
        "Each point is a species × population CLR centroid; lines connect north–south centroids; ",
        round(ELLIPSE_LEVEL * 100), "% ellipses show among-species dispersion within each population group."
      ),
      x = "NMDS1", y = "NMDS2", colour = "Population"
    )

  ggsave(
    file.path(OUTDIR, "05_plots/MASTER_NMDS",
              "MASTER_NMDS_COMBINED_ALL_ELIGIBLE_SPECIES.png"),
    p, width = 13, height = 7, dpi = DPI, bg = "white"
  )
  ggsave(
    file.path(OUTDIR, "05_plots/MASTER_NMDS",
              "MASTER_NMDS_COMBINED_ALL_ELIGIBLE_SPECIES.pdf"),
    p, width = 13, height = 7, bg = "white"
  )
  write.csv(
    scores,
    file.path(OUTDIR, "03_statistics/COMBINED",
              "COMBINED_master_NMDS_population_centroid_scores.csv"),
    row.names = FALSE
  )
  write.csv(
    bind_rows(stress_rows),
    file.path(OUTDIR, "03_statistics/COMBINED",
              "COMBINED_master_NMDS_stress_summary.csv"),
    row.names = FALSE
  )
  list(scores = scores, stress = bind_rows(stress_rows))
}

ordination_c_master <- make_combined_centroid_master_nmds(
  combined_population_clr, combined_population_meta, res_c$distances
)

ordination_summary <- bind_rows(
  ordination_d$summary,
  ordination_v$summary
)
if (nrow(ordination_summary)) {
  fwrite(
    as.data.table(ordination_summary),
    file.path(OUTDIR, "03_statistics",
              "ALL_SPECIES_gap_pair_ordination_summary_DORSAL_VENTRAL.csv")
  )
}


species_patch_counts <- bind_rows(
  composition_dorsal %>%
    count(Species, Group, name = "N_photos") %>%
    mutate(Patch = "DORSAL"),
  composition_ventral %>%
    count(Species, Group, name = "N_photos") %>%
    mutate(Patch = "VENTRAL")
)
write.csv(
  species_patch_counts,
  file.path(OUTDIR, "00_manifests", "successful_citizen_photo_counts.csv"),
  row.names = FALSE
)
