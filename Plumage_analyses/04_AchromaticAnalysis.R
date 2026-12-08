suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(png)
  library(jpeg)
  library(tiff)
})


ROOT_DIR <- "/mnt/hdd/vishwa/vibhav/plumage"
SPECIES_CODES <- c(
  "Acin", "Alpo", "Arst", "Arsu", "Cypa", "Cyti", "Duat",
  "Geci", "Hyaz", "Peru", "Poho", "Pyjo", "Zopa"
)
CITIZEN_SUBDIR <- "citizenscience"
PALAGHAT_SUBDIR <- "Palaghat_gap"
GOA_SUBDIR <- "Goa_gap"
OUT_DIR <- file.path(ROOT_DIR, "ALL_SPECIES_ACHROMATIC_MICHELSON_RESULTS")

GROUP_ORDER <- c("SPG", "NPG", "SGO", "NGO")
GROUP_COLOURS <- c(
  SPG = "#E69F00",
  NPG = "#56B4E9",
  SGO = "#009E73",
  NGO = "#CC79A7"
)

MASK_THRESHOLD <- 0.5
SAVE_PAIR_DATA <- TRUE
IMAGE_PATTERN <- "\\.(png|jpe?g|tiff?)$"
DIRECTIONS <- c("horizontal", "vertical", "diagonal_down_right", "diagonal_down_left")


required_packages <- c("dplyr", "ggplot2", "png", "jpeg", "tiff")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}
if (!dir.exists(ROOT_DIR)) stop("ROOT_DIR does not exist: ", ROOT_DIR)

species_dirs <- file.path(ROOT_DIR, SPECIES_CODES)
missing_species_dirs <- species_dirs[!dir.exists(species_dirs)]
if (length(missing_species_dirs)) {
  warning("Missing species folders (ignored): ", paste(basename(missing_species_dirs), collapse = ", "))
}
species_dirs <- species_dirs[dir.exists(species_dirs)]
if (!length(species_dirs)) stop("No species folders found under ROOT_DIR.")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "pixel_pairs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "statistics"), recursive = TRUE, showWarnings = FALSE)


read_rgb_image <- function(path) {
  ext <- tolower(tools::file_ext(path))
  img <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported image extension: ", path)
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

read_binary_mask <- function(path, threshold = MASK_THRESHOLD) {
  m <- png::readPNG(path)
  if (length(dim(m)) == 2L) {
    intensity <- m
  } else if (length(dim(m)) == 3L) {
    channels <- dim(m)[3]
    if (channels == 1L) {
      intensity <- m[, , 1]
    } else if (channels == 2L) {
      intensity <- m[, , 1] * m[, , 2]
    } else {
      intensity <- (m[, , 1] + m[, , 2] + m[, , 3]) / 3
      if (channels >= 4L) intensity <- intensity * m[, , 4]
    }
  } else {
    stop("Unexpected mask dimensions: ", path)
  }
  intensity >= threshold
}

srgb_to_linear <- function(x) {
  x <- pmin(pmax(x, 0), 1)
  out <- x / 12.92
  hi <- x > 0.04045
  out[hi] <- ((x[hi] + 0.055) / 1.055)^2.4
  out
}

rgb_to_linear_luminance <- function(img) {
  if (length(dim(img)) != 3L || dim(img)[3] < 3L) stop("RGB image needs 3 channels.")
  r <- srgb_to_linear(img[, , 1])
  g <- srgb_to_linear(img[, , 2])
  b <- srgb_to_linear(img[, , 3])
  0.2126729 * r + 0.7151522 * g + 0.0721750 * b
}

get_group_info <- function(photo_id) {
  id <- toupper(photo_id)
  if (grepl("^SPG", id)) return(data.frame(Group = "SPG", Gap = "Palaghat", Side = "South"))
  if (grepl("^NPG", id)) return(data.frame(Group = "NPG", Gap = "Palaghat", Side = "North"))
  if (grepl("^SGO", id)) return(data.frame(Group = "SGO", Gap = "Goa", Side = "South"))
  if (grepl("^NGO", id)) return(data.frame(Group = "NGO", Gap = "Goa", Side = "North"))
  NULL
}

normalise_photo_id <- function(path) {
  id <- tools::file_path_sans_ext(basename(path))
  sub("_RGB$", "", id, ignore.case = TRUE)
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

  for (gap_folder in names(folders)) {
    folder <- folders[[gap_folder]]
    if (!dir.exists(folder)) next
    files <- list.files(folder, pattern = IMAGE_PATTERN, full.names = TRUE, ignore.case = TRUE)
    files <- files[!grepl("_(DORSAL|VENTRAL)_MASK\\.png$", basename(files), ignore.case = TRUE)]

    for (f in files) {
      photo_id <- normalise_photo_id(f)
      info <- get_group_info(photo_id)
      if (is.null(info)) {
        group <- NA_character_; gap <- gap_folder; side <- NA_character_
      } else {
        group <- info$Group; gap <- info$Gap; side <- info$Side
      }
      rows[[length(rows) + 1L]] <- data.frame(
        Species = species,
        Photo_ID = photo_id,
        Group = group,
        Gap = gap,
        Side = side,
        Image_File = f,
        Dorsal_Mask = file.path(folder, "DORSAL_MASKS", paste0(photo_id, "_DORSAL_MASK.png")),
        Ventral_Mask = file.path(folder, "VENTRAL_MASKS", paste0(photo_id, "_VENTRAL_MASK.png")),
        stringsAsFactors = FALSE
      )
    }
  }
  if (!length(rows)) return(data.frame())
  bind_rows(rows)
}

manifest <- bind_rows(lapply(species_dirs, build_species_manifest))
if (!nrow(manifest)) stop("No citizen-science photos found in any species citizenscience folder.")
manifest$Dorsal_Mask_Exists <- file.exists(manifest$Dorsal_Mask)
manifest$Ventral_Mask_Exists <- file.exists(manifest$Ventral_Mask)
manifest$Group <- factor(manifest$Group, levels = GROUP_ORDER)
write.csv(manifest, file.path(OUT_DIR, "citizen_photo_mask_manifest.csv"), row.names = FALSE)

get_direction_pairs <- function(Y, mask, direction) {
  nr <- nrow(Y); nc <- ncol(Y)
  if (direction == "horizontal") {
    if (nc < 2L) return(list(Y1 = numeric(0), Y2 = numeric(0)))
    a <- Y[, seq_len(nc - 1L), drop = FALSE]; b <- Y[, 2:nc, drop = FALSE]
    ma <- mask[, seq_len(nc - 1L), drop = FALSE]; mb <- mask[, 2:nc, drop = FALSE]
  } else if (direction == "vertical") {
    if (nr < 2L) return(list(Y1 = numeric(0), Y2 = numeric(0)))
    a <- Y[seq_len(nr - 1L), , drop = FALSE]; b <- Y[2:nr, , drop = FALSE]
    ma <- mask[seq_len(nr - 1L), , drop = FALSE]; mb <- mask[2:nr, , drop = FALSE]
  } else if (direction == "diagonal_down_right") {
    if (nr < 2L || nc < 2L) return(list(Y1 = numeric(0), Y2 = numeric(0)))
    a <- Y[seq_len(nr - 1L), seq_len(nc - 1L), drop = FALSE]
    b <- Y[2:nr, 2:nc, drop = FALSE]
    ma <- mask[seq_len(nr - 1L), seq_len(nc - 1L), drop = FALSE]
    mb <- mask[2:nr, 2:nc, drop = FALSE]
  } else if (direction == "diagonal_down_left") {
    if (nr < 2L || nc < 2L) return(list(Y1 = numeric(0), Y2 = numeric(0)))
    a <- Y[seq_len(nr - 1L), 2:nc, drop = FALSE]
    b <- Y[2:nr, seq_len(nc - 1L), drop = FALSE]
    ma <- mask[seq_len(nr - 1L), 2:nc, drop = FALSE]
    mb <- mask[2:nr, seq_len(nc - 1L), drop = FALSE]
  } else {
    stop("Unknown direction: ", direction)
  }
  keep <- ma & mb & is.finite(a) & is.finite(b)
  if (!any(keep)) return(list(Y1 = numeric(0), Y2 = numeric(0)))
  list(Y1 = a[keep], Y2 = b[keep])
}

safe_sd <- function(x) if (length(x) < 2L) NA_real_ else stats::sd(x, na.rm = TRUE)

process_one_patch <- function(row, patch, mask_file) {
  message("Processing ", row$Species, " / ", row$Photo_ID, " / ", patch)
  img <- read_rgb_image(row$Image_File)
  mask <- read_binary_mask(mask_file)
  if (!identical(as.integer(dim(mask)), as.integer(dim(img$rgb)[1:2]))) {
    stop("RGB/mask dimensions differ for ", row$Species, " / ", row$Photo_ID, " / ", patch)
  }
  mask <- mask & is.finite(img$alpha) & img$alpha > 0.5
  if (!any(mask)) stop("Mask contains no selected pixels: ", mask_file)

  Y <- rgb_to_linear_luminance(img$rgb)
  bird_Y <- Y[mask]
  bird_Y <- bird_Y[is.finite(bird_Y)]
  if (length(bird_Y) < 2L) stop("Fewer than two valid masked pixels.")

  sample_key <- paste(row$Species, row$Photo_ID, sep = "__")
  pair_file <- file.path(
    OUT_DIR, "pixel_pairs",
    paste0(gsub("[^A-Za-z0-9_-]", "_", sample_key), "_", patch, "_Michelson_pairs.csv.gz")
  )
  pair_con <- NULL
  if (SAVE_PAIR_DATA) {
    pair_con <- gzfile(pair_file, open = "wt")
    on.exit(if (!is.null(pair_con)) close(pair_con), add = TRUE)
    writeLines("Direction,Y1_linear,Y2_linear,Michelson_contrast", pair_con)
  }

  direction_rows <- list()
  contrast_list <- list()
  for (direction in DIRECTIONS) {
    pairs <- get_direction_pairs(Y, mask, direction)
    denom <- pairs$Y1 + pairs$Y2
    valid <- is.finite(denom) & denom > 0
    contrast <- abs(pairs$Y1[valid] - pairs$Y2[valid]) / denom[valid]
    contrast_list[[direction]] <- contrast

    direction_rows[[direction]] <- data.frame(
      Species = row$Species, Photo_ID = row$Photo_ID,
      Group = as.character(row$Group), Gap = row$Gap,
      Side = row$Side, Patch = patch, Direction = direction,
      n_within_patch_pairs = length(denom),
      n_zero_zero_pairs_excluded = sum(!valid),
      n_valid_pairs = length(contrast),
      mean_Michelson_contrast = if (length(contrast)) mean(contrast) else NA_real_,
      median_Michelson_contrast = if (length(contrast)) median(contrast) else NA_real_,
      sd_Michelson_contrast = safe_sd(contrast),
      stringsAsFactors = FALSE
    )

    if (SAVE_PAIR_DATA && length(contrast)) {
      pair_chunk <- data.frame(
        Direction = direction,
        Y1_linear = pairs$Y1[valid],
        Y2_linear = pairs$Y2[valid],
        Michelson_contrast = contrast
      )
      utils::write.table(
        pair_chunk, file = pair_con, sep = ",", row.names = FALSE,
        col.names = FALSE, quote = FALSE
      )
    }
  }

  all_contrast <- unlist(contrast_list, use.names = FALSE)
  if (!length(all_contrast)) stop("No valid neighbouring pairs with positive summed luminance.")

  photo_summary <- data.frame(
    Species = row$Species,
    Photo_ID = row$Photo_ID,
    Sample_ID = sample_key,
    Group = as.character(row$Group),
    Gap = row$Gap,
    Side = row$Side,
    Patch = patch,
    Image_File = row$Image_File,
    Mask_File = mask_file,
    n_bird_pixels = length(bird_Y),
    n_valid_pixel_pairs = length(all_contrast),
    n_zero_zero_pairs_excluded = sum(vapply(direction_rows, function(z) z$n_zero_zero_pairs_excluded, numeric(1))),
    Y_linear_min = min(bird_Y),
    Y_linear_max = max(bird_Y),
    mean_Michelson_contrast = mean(all_contrast),
    median_Michelson_contrast = median(all_contrast),
    sd_Michelson_contrast = safe_sd(all_contrast),
    Pair_data_file = if (SAVE_PAIR_DATA) pair_file else NA_character_,
    stringsAsFactors = FALSE
  )
  list(summary = photo_summary, directions = bind_rows(direction_rows))
}

summary_rows <- list()
direction_rows <- list()
log_rows <- list()

for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, , drop = FALSE]
  if (is.na(row$Group)) {
    for (patch in c("DORSAL", "VENTRAL")) {
      log_rows[[length(log_rows) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "SKIPPED", Message = "Filename did not start with SPG, NPG, SGO or NGO."
      )
    }
    next
  }

  masks <- c(DORSAL = row$Dorsal_Mask[1], VENTRAL = row$Ventral_Mask[1])
  for (patch in names(masks)) {
    mask_file <- masks[[patch]]
    if (!file.exists(mask_file)) {
      log_rows[[length(log_rows) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "SKIPPED", Message = paste("No", patch, "mask found; no value imputed.")
      )
      next
    }

    ans <- tryCatch(process_one_patch(row, patch, mask_file), error = function(e) e)
    if (inherits(ans, "error")) {
      log_rows[[length(log_rows) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "ERROR", Message = conditionMessage(ans)
      )
      warning("Failed ", row$Species, " / ", row$Photo_ID, " / ", patch,
              ": ", conditionMessage(ans))
    } else {
      summary_rows[[length(summary_rows) + 1L]] <- ans$summary
      direction_rows[[length(direction_rows) + 1L]] <- ans$directions
      log_rows[[length(log_rows) + 1L]] <- data.frame(
        Species = row$Species, Photo_ID = row$Photo_ID, Patch = patch,
        Status = "OK", Message = if (SAVE_PAIR_DATA) ans$summary$Pair_data_file else "Pair-level data not saved."
      )
    }
  }
  if (i %% 10L == 0L) invisible(gc())
}

if (!length(summary_rows)) stop("No photo/patch combinations processed successfully. Check processing_log.csv.")
photo_summary <- bind_rows(summary_rows) %>%
  mutate(Group = factor(Group, levels = GROUP_ORDER)) %>%
  arrange(Species, Patch, Gap, Group, Photo_ID)
direction_summary <- bind_rows(direction_rows) %>%
  mutate(Group = factor(Group, levels = GROUP_ORDER))
processing_log <- bind_rows(log_rows)

write.csv(photo_summary, file.path(OUT_DIR, "photo_patch_Michelson_summary.csv"), row.names = FALSE)
write.csv(direction_summary, file.path(OUT_DIR, "direction_level_Michelson_summary.csv"), row.names = FALSE)
write.csv(processing_log, file.path(OUT_DIR, "processing_log.csv"), row.names = FALSE)

group_desc <- photo_summary %>%
  group_by(Species, Patch, Gap, Group) %>%
  summarise(
    n_photos = n(),
    mean_of_photo_means = mean(mean_Michelson_contrast, na.rm = TRUE),
    median_of_photo_medians = median(median_Michelson_contrast, na.rm = TRUE),
    sd_of_photo_means = if (n() > 1L) sd(mean_Michelson_contrast, na.rm = TRUE) else NA_real_,
    IQR_of_photo_means = IQR(mean_Michelson_contrast, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(group_desc, file.path(OUT_DIR, "group_level_descriptives_by_species.csv"), row.names = FALSE)

pair_definitions <- list(Palaghat = c("NPG", "SPG"), Goa = c("NGO", "SGO"))
test_rows <- list()
for (sp in unique(photo_summary$Species)) {
  for (patch in c("DORSAL", "VENTRAL")) {
    for (gap in names(pair_definitions)) {
      pair <- pair_definitions[[gap]]
      d <- photo_summary %>% filter(Species == sp, Patch == patch, Gap == gap)
      x <- d$mean_Michelson_contrast[as.character(d$Group) == pair[1]]
      y <- d$mean_Michelson_contrast[as.character(d$Group) == pair[2]]
      x <- x[is.finite(x)]; y <- y[is.finite(y)]
      wt <- if (length(x) >= 2L && length(y) >= 2L) {
        tryCatch(stats::wilcox.test(x, y, exact = FALSE), error = function(e) NULL)
      } else NULL
      test_rows[[length(test_rows) + 1L]] <- data.frame(
        Species = sp, Patch = patch, Gap = gap,
        Group1 = pair[1], Group2 = pair[2], N1 = length(x), N2 = length(y),
        Median1 = if (length(x)) median(x) else NA_real_,
        Median2 = if (length(y)) median(y) else NA_real_,
        P_value = if (is.null(wt)) NA_real_ else wt$p.value,
        Status = if (is.null(wt)) "Insufficient photos (need >=2 per group)" else "OK",
        stringsAsFactors = FALSE
      )
    }
  }
}
wilcoxon_results <- bind_rows(test_rows) %>%
  group_by(Patch, Gap) %>%
  mutate(P_BH_within_patch_gap = p.adjust(P_value, method = "BH")) %>%
  ungroup()
write.csv(wilcoxon_results, file.path(OUT_DIR, "north_south_Wilcoxon_by_species.csv"), row.names = FALSE)


for (patch in c("DORSAL", "VENTRAL")) {
  for (gap in names(pair_definitions)) {
    plot_dat <- photo_summary %>% filter(Patch == patch, Gap == gap)
    if (!nrow(plot_dat)) next
    plot_dat$Group <- droplevels(plot_dat$Group)
    p <- ggplot(plot_dat, aes(x = Group, y = mean_Michelson_contrast, colour = Group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.2) +
      geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7) +
      facet_wrap(~Species, scales = "free_y") +
      scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
      theme_classic(base_size = 13) +
      theme(legend.position = "none", strip.text = element_text(face = "bold")) +
      labs(
        title = paste("Citizen-science", patch, "Michelson contrast:", gap, "Gap"),
        subtitle = "Each point is a photograph-level mean; pixel pairs are not treated as independent replicates.",
        x = "Population", y = "Mean adjacent-pixel Michelson contrast"
      )
    ggsave(
      file.path(OUT_DIR, "plots", paste0("ALL_SPECIES_", patch, "_", gap, "_Michelson.png")),
      p, width = 12, height = max(7, 2.6 * length(unique(plot_dat$Species))),
      dpi = 300, bg = "white"
    )
  }
}

#complete