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

set.seed(123)

# Paths
MUSEUM_DIR <- "C:/Users/vibha/Downloads/INWE_dorsal"
CITIZEN_RGB <- "C:/Users/vibha/Downloads/INWE_citizen/RGB"
CITIZEN_MASK <- "C:/Users/vibha/Downloads/INWE_citizen/MASK"

OUTDIR <- "C:/Users/vibha/Downloads/INWE_citizen/INWE_dorsal_K8_chromaticity_FINAL"

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

for(d in c(
  "01_reference",
  "02_mapping",
  "03_statistics",
  "04_class_interpretation",
  "05_plots"
)){
  dir.create(
    file.path(OUTDIR, d),
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Read museum reference
museum_files <- list.files(
  MUSEUM_DIR,
  pattern = "\\.(xlsx|xls|csv)$",
  full.names = TRUE,
  ignore.case = TRUE
)

#if(length(museum_files) == 0){
 # stop("No museum Excel/CSV file found in: ", MUSEUM_DIR)
#}

museum_file <- museum_files[
  grepl(
    "10000_profile",
    basename(museum_files),
    ignore.case = TRUE
  )
][1]

if(is.na(museum_file)){
  museum_file <- museum_files[1]
}

cat("Museum file:", museum_file, "\n")

if(grepl("\\.csv$", museum_file, ignore.case = TRUE)){
  museum <- read.csv(
    museum_file,
    check.names = FALSE
  )
} else {
  museum <- read_excel(
    museum_file
  )
}

names(museum) <- make.unique(names(museum))

required_cols <- c(
  "Specimen",
  "R",
  "G",
  "B"
)

missing_cols <- setdiff(
  required_cols,
  names(museum)
)

if(length(missing_cols) > 0){
  stop(
    "Missing museum columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

museum <- museum %>%
  mutate(
    Specimen = as.character(Specimen),
    R = as.numeric(R),
    G = as.numeric(G),
    B = as.numeric(B)
  ) %>%
  filter(
    is.finite(R),
    is.finite(G),
    is.finite(B),
    R >= 0,
    G >= 0,
    B >= 0,
    R + G + B > 0
  ) %>%
  mutate(
    total = R + G + B,
    r = R / total,
    g = G / total,
    b = B / total
  )

write.csv(
  museum,
  file.path(
    OUTDIR,
    "01_reference",
    "museum_RGB_chromaticity.csv"
  ),
  row.names = FALSE
)

# Balanced museum sample for K diagnostics and K8 fitting
K_PIXELS_PER_SPECIMEN <- 500

museum_split <- split(
  museum,
  museum$Specimen
)

museum_fit <- bind_rows(
  lapply(
    museum_split,
    function(x){
      
      n_take <- min(
        K_PIXELS_PER_SPECIMEN,
        nrow(x)
      )
      
      x[
        sample(
          seq_len(nrow(x)),
          n_take
        ),
        ,
        drop = FALSE
      ]
    }
  )
)

X_fit <- as.matrix(
  museum_fit[, c("r", "g", "b")]
)

# K diagnostics
K_VALUES <- 2:16

k_diag <- map_dfr(
  K_VALUES,
  function(k){
    
    km <- kmeans(
      X_fit,
      centers = k,
      nstart = 50,
      iter.max = 200
    )
    
    sil <- silhouette(
      km$cluster,
      dist(X_fit)
    )
    
    tibble(
      K = k,
      WSS = km$tot.withinss,
      Silhouette = mean(sil[, 3])
    )
  }
)

write.csv(
  k_diag,
  file.path(
    OUTDIR,
    "01_reference",
    "K_diagnostics_chromaticity.csv"
  ),
  row.names = FALSE
)

p_wss <- ggplot(
  k_diag,
  aes(K, WSS)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  theme_classic(base_size = 16) +
  labs(
    title = "Museum RGB chromaticity K diagnostics",
    x = "Number of colour classes (K)",
    y = "Within-cluster sum of squares"
  )

p_sil <- ggplot(
  k_diag,
  aes(K, Silhouette)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  theme_classic(base_size = 16) +
  labs(
    title = "Museum RGB chromaticity silhouette",
    x = "Number of colour classes (K)",
    y = "Mean silhouette width"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "K_diagnostics_WSS.png"
  ),
  p_wss,
  width = 8,
  height = 6,
  dpi = 900
)

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "K_diagnostics_silhouette.png"
  ),
  p_sil,
  width = 8,
  height = 6,
  dpi = 900
)

# ============================================================
# APPROVED DISPLAY PALETTE
# EXACT palette from your earlier correct figure
# ============================================================

FROZEN_CENTRES_RGB8 <- data.frame(
  Class = paste0("Class_", 1:8),
  R = c(97, 105, 110, 115, 119, 123, 131, 144),
  G = c(87,  92, 100,  92, 104,  95, 103, 108),
  B = c(71,  58,  45,  48,  31,  36,  21,   3)
)

FROZEN_CENTRES_RGB8 <- FROZEN_CENTRES_RGB8 %>%
  mutate(
    Hex = rgb(
      R,
      G,
      B,
      maxColorValue = 255
    ),
    total = R + G + B,
    r = R / total,
    g = G / total,
    b = B / total
  )

write.csv(
  FROZEN_CENTRES_RGB8,
  file.path(
    OUTDIR,
    "01_reference",
    "APPROVED_DISPLAY_PALETTE_K8.csv"
  ),
  row.names = FALSE
)

# ============================================================
# TRUE MUSEUM-DERIVED K8 CENTRES
# ============================================================

km8 <- kmeans(
  X_fit,
  centers = 8,
  nstart = 100,
  iter.max = 500
)

museum_k8 <- as.data.frame(
  km8$centers
)

names(museum_k8) <- c(
  "r",
  "g",
  "b"
)

museum_k8$Kmeans_Class <- seq_len(
  nrow(museum_k8)
)

# Match TRUE museum K8 centres to the approved palette
# using minimum total chromaticity distance.
palette_chroma <- as.matrix(
  FROZEN_CENTRES_RGB8[
    ,
    c("r", "g", "b")
  ]
)

true_chroma <- as.matrix(
  museum_k8[
    ,
    c("r", "g", "b")
  ]
)

cost <- matrix(
  0,
  nrow = 8,
  ncol = 8
)

for(i in 1:8){
  for(j in 1:8){
    
    cost[i, j] <- sum(
      (
        true_chroma[i, ] -
          palette_chroma[j, ]
      )^2
    )
  }
}

assignment <- solve_LSAP(
  cost,
  maximum = FALSE
)

assignment <- as.integer(
  assignment
)

museum_k8$Class <- paste0(
  "Class_",
  assignment
)

museum_k8 <- museum_k8 %>%
  arrange(
    match(
      Class,
      paste0("Class_", 1:8)
    )
  )

# Euclidean distance between true centre and approved palette centre
museum_k8$Display_Centre_Distance <- NA_real_

for(i in 1:8){
  
  cls <- museum_k8$Class[i]
  
  palette_row <- which(
    FROZEN_CENTRES_RGB8$Class == cls
  )
  
  museum_k8$Display_Centre_Distance[i] <- sqrt(
    sum(
      (
        as.numeric(
          museum_k8[i, c("r", "g", "b")]
        ) -
          as.numeric(
            FROZEN_CENTRES_RGB8[
              palette_row,
              c("r", "g", "b")
            ]
          )
      )^2
    )
  )
}

write.csv(
  museum_k8,
  file.path(
    OUTDIR,
    "01_reference",
    "TRUE_MUSEUM_DERIVED_K8_CHROMATICITY_CENTRES.csv"
  ),
  row.names = FALSE
)

cat("\nTRUE museum-derived K8 centres:\n")
print(
  museum_k8 %>%
    mutate(
      across(
        c(r, g, b, Display_Centre_Distance),
        ~ round(.x, 6)
      )
    )
)

# Analytical centres used for citizen classification
K8_ANALYTICAL_CENTRES <- museum_k8 %>%
  select(
    Class,
    r,
    g,
    b
  )

# Matrix for classifier
K8_CENTRE_MATRIX <- as.matrix(
  K8_ANALYTICAL_CENTRES[
    ,
    c("r", "g", "b")
  ]
)

# Palette plot
palette_plot <- FROZEN_CENTRES_RGB8 %>%
  mutate(
    Class = factor(
      Class,
      levels = paste0("Class_", 1:8)
    )
  )

p_palette <- ggplot(
  palette_plot,
  aes(
    x = Class,
    y = 1,
    fill = Class
  )
) +
  geom_tile(
    width = 0.9,
    height = 0.8
  ) +
  scale_fill_manual(
    values = setNames(
      palette_plot$Hex,
      palette_plot$Class
    )
  ) +
  coord_cartesian(
    ylim = c(0.5, 1.5)
  ) +
  theme_void(base_size = 18) +
  theme(
    legend.position = "right",
    plot.title = element_text(
      face = "bold",
      size = 22
    ),
    axis.text.x = element_text(
      size = 14,
      colour = "black"
    )
  ) +
  labs(
    title = "Frozen museum-derived Chromaticity K8 reference",
    fill = "Colour class"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "FROZEN_CHROMATICITY_K8_PALETTE.png"
  ),
  p_palette,
  width = 12,
  height = 5,
  dpi = 900
)

# Image readers
read_rgb_image <- function(path){
  
  ext <- tolower(
    tools::file_ext(path)
  )
  
  x <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported RGB format: ", ext)
  )
  
  if(length(dim(x)) != 3){
    stop("RGB image is not a 3D array.")
  }
  
  if(dim(x)[3] < 3){
    stop("RGB image has fewer than 3 channels.")
  }
  
  x <- x[, , 1:3, drop = FALSE]
  
  if(max(x, na.rm = TRUE) > 1){
    x <- x / 255
  }
  
  x
}

read_mask_image <- function(path){
  
  ext <- tolower(
    tools::file_ext(path)
  )
  
  x <- switch(
    ext,
    png = png::readPNG(path),
    jpg = jpeg::readJPEG(path),
    jpeg = jpeg::readJPEG(path),
    tif = tiff::readTIFF(path, native = FALSE),
    tiff = tiff::readTIFF(path, native = FALSE),
    stop("Unsupported mask format: ", ext)
  )
  
  if(length(dim(x)) == 2){
    m <- x
  } else {
    m <- x[, , 1]
  }
  
  if(max(m, na.rm = TRUE) > 1){
    m <- m / 255
  }
  
  m
}

# Match NIL01_RGB.png -> NIL01_MASK.png
find_mask <- function(
    rgb_file,
    mask_dir
){
  
  rgb_stem <- tolower(
    tools::file_path_sans_ext(
      basename(rgb_file)
    )
  )
  
  sample_id <- sub(
    "_rgb$",
    "",
    rgb_stem,
    ignore.case = TRUE
  )
  
  mask_files <- list.files(
    mask_dir,
    pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  mask_stems <- tolower(
    tools::file_path_sans_ext(
      basename(mask_files)
    )
  )
  
  mask_ids <- sub(
    "_mask$",
    "",
    mask_stems,
    ignore.case = TRUE
  )
  
  hit <- which(
    mask_ids == sample_id
  )
  
  if(length(hit) > 0){
    return(mask_files[hit[1]])
  }
  
  NA_character_
}

nearest_class <- function(
    X,
    centres,
    chunk_size = 100000
){
  
  X <- as.matrix(X)
  centres <- as.matrix(centres)
  
  result <- integer(
    nrow(X)
  )
  
  starts <- seq(
    1,
    nrow(X),
    by = chunk_size
  )
  
  for(st in starts){
    
    en <- min(
      st + chunk_size - 1,
      nrow(X)
    )
    
    Xi <- X[
      st:en,
      ,
      drop = FALSE
    ]
    
    d <- sapply(
      seq_len(nrow(centres)),
      function(k){
        
        rowSums(
          sweep(
            Xi,
            2,
            centres[k, ],
            "-"
          )^2
        )
      }
    )
    
    result[
      st:en
    ] <- max.col(
      -d,
      ties.method = "first"
    )
  }
  
  result
}

# Citizen images
citizen_files <- list.files(
  CITIZEN_RGB,
  pattern = "\\.(jpg|jpeg|png|tif|tiff)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if(length(citizen_files) == 0){
  stop(
    "No citizen RGB images found in: ",
    CITIZEN_RGB
  )
}

get_subspecies <- function(x){
  
  f <- tolower(
    basename(x)
  )
  
  case_when(
    grepl("^sal", f) ~ "SAL",
    grepl("^pal", f) ~ "PAL",
    grepl("^nil", f) ~ "NIL",
    TRUE ~ NA_character_
  )
}

citizen_table <- tibble(
  RGB_File = citizen_files,
  File = basename(citizen_files),
  Subspecies = get_subspecies(citizen_files)
) %>%
  filter(
    !is.na(Subspecies)
  ) %>%
  mutate(
    MASK_File = map_chr(
      RGB_File,
      find_mask,
      mask_dir = CITIZEN_MASK
    )
  )

cat("\nCitizen images:", nrow(citizen_table), "\n")
cat("\nSubspecies:\n")
print(
  table(
    citizen_table$Subspecies
  )
)

cat("\nMask matching:\n")
print(
  table(
    is.na(citizen_table$MASK_File)
  )
)

if(any(is.na(citizen_table$MASK_File))){
  
  warning(
    sum(
      is.na(citizen_table$MASK_File)
    ),
    " images have no matching mask and will be skipped."
  )
}

citizen_table <- citizen_table %>%
  filter(
    !is.na(MASK_File)
  )

write.csv(
  citizen_table,
  file.path(
    OUTDIR,
    "02_mapping",
    "citizen_image_manifest.csv"
  ),
  row.names = FALSE
)

process_one_image <- function(
    rgb_file,
    mask_file,
    subspecies
){
  
  cat(
    "\nProcessing:",
    basename(rgb_file),
    "\n"
  )
  
  rgb <- read_rgb_image(
    rgb_file
  )
  
  mask <- read_mask_image(
    mask_file
  )
  
  if(
    dim(rgb)[1] != dim(mask)[1] ||
    dim(rgb)[2] != dim(mask)[2]
  ){
    stop(
      "RGB and mask dimensions do not match."
    )
  }
  
  keep <- is.finite(mask) &
    mask > 0.5
  
  if(sum(keep) == 0){
    stop(
      "Mask has zero foreground pixels."
    )
  }
  
  R <- rgb[, , 1][keep]
  G <- rgb[, , 2][keep]
  B <- rgb[, , 3][keep]
  
  dat <- tibble(
    R = as.numeric(R),
    G = as.numeric(G),
    B = as.numeric(B)
  ) %>%
    filter(
      is.finite(R),
      is.finite(G),
      is.finite(B),
      R >= 0,
      G >= 0,
      B >= 0
    ) %>%
    mutate(
      total = R + G + B
    ) %>%
    filter(
      total > 0
    ) %>%
    mutate(
      r = R / total,
      g = G / total,
      b = B / total
    )
  
  if(nrow(dat) == 0){
    stop(
      "No usable dorsal pixels."
    )
  }
  
  cls <- nearest_class(
    as.matrix(
      dat[, c("r", "g", "b")]
    ),
    K8_CENTRE_MATRIX
  )
  
  dat$Class <- factor(
    paste0(
      "Class_",
      cls
    ),
    levels = paste0(
      "Class_",
      1:8
    )
  )
  
  class_levels <- paste0(
    "Class_",
    1:8
  )
  
  props <- prop.table(
    table(
      factor(
        dat$Class,
        levels = class_levels
      )
    )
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
    Mean_b = mean(dat$b)
  )
  
  for(k in seq_along(class_levels)){
    result[[class_levels[k]]] <- as.numeric(
      props[k]
    )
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

mapped <- vector(
  "list",
  nrow(citizen_table)
)

errors <- vector(
  "list",
  nrow(citizen_table)
)

for(i in seq_len(nrow(citizen_table))){
  
  mapped[[i]] <- tryCatch({
    
    process_one_image(
      citizen_table$RGB_File[i],
      citizen_table$MASK_File[i],
      citizen_table$Subspecies[i]
    )
    
  }, error = function(e){
    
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
  })
}

successful <- !vapply(
  mapped,
  is.null,
  logical(1)
)

cat(
  "\nSuccessful:",
  sum(successful),
  "/",
  length(mapped),
  "\n"
)

if(any(!successful)){
  
  error_table <- bind_rows(
    errors
  )
  
  write.csv(
    error_table,
    file.path(
      OUTDIR,
      "02_mapping",
      "mapping_errors.csv"
    ),
    row.names = FALSE
  )
  
  print(error_table)
}

mapped <- mapped[
  successful
]

if(length(mapped) == 0){
  stop(
    "No citizen images were successfully processed."
  )
}

composition_data <- bind_rows(
  lapply(
    mapped,
    `[[`,
    "composition"
  )
)

pixel_data <- bind_rows(
  lapply(
    mapped,
    `[[`,
    "pixels"
  )
)

write.csv(
  composition_data,
  file.path(
    OUTDIR,
    "02_mapping",
    "K8_citizen_colour_compositions.csv"
  ),
  row.names = FALSE
)

write.csv(
  pixel_data,
  file.path(
    OUTDIR,
    "02_mapping",
    "K8_citizen_classified_pixels.csv"
  ),
  row.names = FALSE
)

# Mean K8 composition
class_cols <- paste0(
  "Class_",
  1:8
)

mean_comp <- composition_data %>%
  group_by(Subspecies) %>%
  summarise(
    across(
      all_of(class_cols),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

write.csv(
  mean_comp,
  file.path(
    OUTDIR,
    "03_statistics",
    "mean_K8_composition_by_subspecies.csv"
  ),
  row.names = FALSE
)

print(
  mean_comp %>%
    mutate(
      across(
        all_of(class_cols),
        ~ round(.x, 4)
      )
    )
)

# Aitchison centroids
comp_mat <- composition_data %>%
  select(
    all_of(class_cols)
  ) %>%
  as.matrix()

EPS <- 1e-6

comp_mat <- comp_mat + EPS
comp_mat <- comp_mat / rowSums(comp_mat)

clr_mat <- t(
  apply(
    comp_mat,
    1,
    function(x){
      
      lx <- log(x)
      
      lx - mean(lx)
    }
  )
)

clr_df <- as.data.frame(
  clr_mat
)

names(clr_df) <- class_cols

clr_df$File <- composition_data$File
clr_df$Subspecies <- composition_data$Subspecies

aitchison_centroids <- clr_df %>%
  group_by(Subspecies) %>%
  summarise(
    across(
      all_of(class_cols),
      mean
    ),
    .groups = "drop"
  )

write.csv(
  aitchison_centroids,
  file.path(
    OUTDIR,
    "03_statistics",
    "Aitchison_centroids.csv"
  ),
  row.names = FALSE
)

# Aitchison distance matrix
groups <- c(
  "NIL",
  "PAL",
  "SAL"
)

centroid_mat <- aitchison_centroids %>%
  filter(
    Subspecies %in% groups
  )

centroid_mat <- as.matrix(
  centroid_mat[, class_cols]
)

rownames(centroid_mat) <- groups

aitchison_dist <- as.matrix(
  dist(
    centroid_mat,
    method = "euclidean"
  )
)

write.csv(
  aitchison_dist,
  file.path(
    OUTDIR,
    "03_statistics",
    "Aitchison_centroid_distance_matrix.csv"
  )
)

cat("\nAitchison centroid distances:\n")
print(
  round(
    aitchison_dist,
    4
  )
)

# Aitchison class contributions
pair_list <- list(
  c("NIL", "PAL"),
  c("NIL", "SAL"),
  c("PAL", "SAL")
)

contribution_results <- map_dfr(
  pair_list,
  function(pair){
    
    g1 <- pair[1]
    g2 <- pair[2]
    
    delta <- centroid_mat[g1, ] -
      centroid_mat[g2, ]
    
    sq <- delta^2
    
    tibble(
      Comparison = paste(
        g1,
        "vs",
        g2
      ),
      Class = names(delta),
      Delta_CLR = as.numeric(delta),
      Squared_Difference = as.numeric(sq),
      Contribution_percent =
        100 * as.numeric(sq) / sum(sq)
    )
  }
) %>%
  left_join(
    FROZEN_CENTRES_RGB8 %>%
      select(
        Class,
        R,
        G,
        B,
        Hex
      ),
    by = "Class"
  )

write.csv(
  contribution_results,
  file.path(
    OUTDIR,
    "04_class_interpretation",
    "Aitchison_class_contributions.csv"
  ),
  row.names = FALSE
)

# Class-level Kruskal-Wallis
kw_class <- map_dfr(
  class_cols,
  function(cl){
    
    d <- composition_data %>%
      select(
        Subspecies,
        value = all_of(cl)
      )
    
    kt <- kruskal.test(
      value ~ Subspecies,
      data = d
    )
    
    tibble(
      Class = cl,
      Chi_squared =
        unname(kt$statistic),
      df =
        unname(kt$parameter),
      p_value =
        kt$p.value
    )
  }
) %>%
  mutate(
    p_BH = p.adjust(
      p_value,
      method = "BH"
    )
  )

write.csv(
  kw_class,
  file.path(
    OUTDIR,
    "03_statistics",
    "K8_class_Kruskal_Wallis.csv"
  ),
  row.names = FALSE
)

# Pairwise Wilcoxon for each class
pairwise_class <- map_dfr(
  class_cols,
  function(cl){
    
    pairs <- combn(
      groups,
      2,
      simplify = FALSE
    )
    
    map_dfr(
      pairs,
      function(pair){
        
        a <- composition_data %>%
          filter(
            Subspecies == pair[1]
          ) %>%
          pull(
            all_of(cl)
          )
        
        b <- composition_data %>%
          filter(
            Subspecies == pair[2]
          ) %>%
          pull(
            all_of(cl)
          )
        
        wt <- wilcox.test(
          a,
          b,
          exact = FALSE
        )
        
        tibble(
          Class = cl,
          Group1 = pair[1],
          Group2 = pair[2],
          p_value = wt$p.value
        )
      }
    )
  }
) %>%
  group_by(Class) %>%
  mutate(
    p_BH_within_class = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  ungroup()

write.csv(
  pairwise_class,
  file.path(
    OUTDIR,
    "03_statistics",
    "K8_class_pairwise_Wilcoxon.csv"
  ),
  row.names = FALSE
)

# Photo-level RGB chromaticity
photo_chroma <- composition_data %>%
  select(
    File,
    Subspecies,
    Mean_R,
    Mean_G,
    Mean_B
  ) %>%
  mutate(
    total = Mean_R + Mean_G + Mean_B,
    r = Mean_R / total,
    g = Mean_G / total,
    b = Mean_B / total
  )

write.csv(
  photo_chroma,
  file.path(
    OUTDIR,
    "03_statistics",
    "citizen_photo_chromaticity.csv"
  ),
  row.names = FALSE
)

# Chromaticity KW
kw_chroma <- map_dfr(
  c("r", "g", "b"),
  function(ch){
    
    kt <- kruskal.test(
      photo_chroma[[ch]] ~
        photo_chroma$Subspecies
    )
    
    tibble(
      Channel = ch,
      Chi_squared =
        unname(kt$statistic),
      df =
        unname(kt$parameter),
      p_value =
        kt$p.value
    )
  }
) %>%
  mutate(
    p_BH = p.adjust(
      p_value,
      method = "BH"
    )
  )

write.csv(
  kw_chroma,
  file.path(
    OUTDIR,
    "03_statistics",
    "chromaticity_Kruskal_Wallis.csv"
  ),
  row.names = FALSE
)

# Chromaticity pairwise Wilcoxon
pairwise_chroma <- map_dfr(
  c("r", "g", "b"),
  function(ch){
    
    pairs <- combn(
      groups,
      2,
      simplify = FALSE
    )
    
    map_dfr(
      pairs,
      function(pair){
        
        a <- photo_chroma %>%
          filter(
            Subspecies == pair[1]
          ) %>%
          pull(
            all_of(ch)
          )
        
        b <- photo_chroma %>%
          filter(
            Subspecies == pair[2]
          ) %>%
          pull(
            all_of(ch)
          )
        
        wt <- wilcox.test(
          a,
          b,
          exact = FALSE
        )
        
        tibble(
          Channel = ch,
          Group1 = pair[1],
          Group2 = pair[2],
          p_value = wt$p.value
        )
      }
    )
  }
) %>%
  group_by(Channel) %>%
  mutate(
    p_BH = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  ungroup()

write.csv(
  pairwise_chroma,
  file.path(
    OUTDIR,
    "03_statistics",
    "chromaticity_pairwise_Wilcoxon.csv"
  ),
  row.names = FALSE
)

# Composition heatmap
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
  aes(
    x = Subspecies,
    y = Class,
    fill = Proportion
  )
) +
  geom_tile(
    colour = "white"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        Proportion
      )
    ),
    size = 4
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black"
  ) +
  theme_classic(
    base_size = 17
  ) +
  labs(
    title = "Mean K8 class abundance",
    x = "Subspecies",
    y = "Colour class",
    fill = "Proportion"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "K8_class_subspecies_heatmap.png"
  ),
  p_heat,
  width = 8,
  height = 8,
  dpi = 900
)

# Stacked composition
composition_long2 <- mean_comp %>%
  pivot_longer(
    cols = all_of(class_cols),
    names_to = "Class",
    values_to = "Proportion"
  ) %>%
  left_join(
    FROZEN_CENTRES_RGB8 %>%
      select(
        Class,
        Hex
      ),
    by = "Class"
  )

composition_long2$Class <- factor(
  composition_long2$Class,
  levels = class_cols
)

p_composition <- ggplot(
  composition_long2,
  aes(
    x = Subspecies,
    y = Proportion,
    fill = Class
  )
) +
  geom_col(
    width = 0.7
  ) +
  scale_fill_manual(
    values = setNames(
      FROZEN_CENTRES_RGB8$Hex,
      FROZEN_CENTRES_RGB8$Class
    )
  ) +
  scale_y_continuous(
    labels = percent_format()
  ) +
  theme_classic(
    base_size = 18
  ) +
  labs(
    title = "Mean frozen K8 colour composition",
    x = "Subspecies",
    y = "Dorsal pixel proportion",
    fill = "Colour class"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "mean_K8_colour_composition.png"
  ),
  p_composition,
  width = 9,
  height = 7,
  dpi = 900
)

# Aitchison distance heatmap
distance_df <- as.data.frame(
  as.table(
    aitchison_dist
  )
)

names(distance_df) <- c(
  "Group1",
  "Group2",
  "Distance"
)

p_dist <- ggplot(
  distance_df,
  aes(
    Group1,
    Group2,
    fill = Distance
  )
) +
  geom_tile(
    colour = "white"
  ) +
  geom_text(
    aes(
      label = round(
        Distance,
        3
      )
    ),
    size = 6
  ) +
  scale_fill_gradient(
    low = "white",
    high = "black"
  ) +
  theme_classic(
    base_size = 18
  ) +
  labs(
    title = "Aitchison distances among subspecies",
    x = NULL,
    y = NULL,
    fill = "Aitchison\ndistance"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "Aitchison_centroid_distances.png"
  ),
  p_dist,
  width = 8,
  height = 7,
  dpi = 900
)

# Aitchison class contributions
p_contribution <- ggplot(
  contribution_results,
  aes(
    x = reorder(
      Class,
      Contribution_percent
    ),
    y = Contribution_percent,
    fill = Class
  )
) +
  geom_col(
    width = 0.75
  ) +
  facet_wrap(
    ~ Comparison,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = setNames(
      FROZEN_CENTRES_RGB8$Hex,
      FROZEN_CENTRES_RGB8$Class
    )
  ) +
  coord_flip() +
  theme_classic(
    base_size = 16
  ) +
  theme(
    legend.position = "none"
  ) +
  labs(
    title = "Class contributions to Aitchison centroid divergence",
    x = "Colour class",
    y = "Contribution to squared Aitchison distance (%)"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "Aitchison_class_contributions.png"
  ),
  p_contribution,
  width = 11,
  height = 8,
  dpi = 900
)

# Raw dorsal chromaticity violin
chroma_long <- photo_chroma %>%
  pivot_longer(
    cols = c(r, g, b),
    names_to = "Channel",
    values_to = "Value"
  )

p_chroma <- ggplot(
  chroma_long,
  aes(
    x = Subspecies,
    y = Value,
    fill = Subspecies
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.7
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA
  ) +
  facet_wrap(
    ~ Channel,
    scales = "free_y"
  ) +
  theme_classic(
    base_size = 18
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "Citizen-science dorsal RGB chromaticity",
    x = "Subspecies",
    y = "Chromaticity"
  )

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "dorsal_chromaticity_violin.png"
  ),
  p_chroma,
  width = 11,
  height = 7,
  dpi = 900
)

# Class interpretation master table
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
    kw_class %>%
      select(
        Class,
        KW_p = p_value,
        KW_p_BH = p_BH
      ),
    by = "Class"
  ) %>%
  mutate(
    Green_index = G / (R + B),
    Yellow_index = (R + G) / 2 - B
  )

write.csv(
  class_interpretation,
  file.path(
    OUTDIR,
    "04_class_interpretation",
    "K8_class_interpretation_master.csv"
  ),
  row.names = FALSE
)

# Final output
cat("\n========================================\n")
cat("FROZEN DISPLAY PALETTE\n")
cat("========================================\n")

print(
  FROZEN_CENTRES_RGB8 %>%
    select(
      Class,
      R,
      G,
      B,
      Hex
    )
)

cat("\n========================================\n")
cat("TRUE MUSEUM K8 CENTRES USED FOR CLASSIFICATION\n")
cat("========================================\n")

print(
  museum_k8 %>%
    mutate(
      across(
        c(r, g, b, Display_Centre_Distance),
        ~ round(.x, 6)
      )
    )
)

cat("\n========================================\n")
cat("AITCHISON DISTANCES\n")
cat("========================================\n")

print(
  round(
    aitchison_dist,
    4
  )
)

cat("\n========================================\n")
cat("K8 CLASS KRUSKAL-WALLIS\n")
cat("========================================\n")

print(
  kw_class %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 6)
      )
    )
)

cat("\n========================================\n")
cat("CHROMATICITY KRUSKAL-WALLIS\n")
cat("========================================\n")

print(
  kw_chroma %>%
    mutate(
      across(
        where(is.numeric),
        ~ round(.x, 6)
      )
    )
)

# ============================================================
# NMDS ORDINATION OF K8 COLOUR COMPOSITIONS
# Aitchison distance + subspecies centroids
# ============================================================

if(!"vegan" %in% rownames(installed.packages())){
  install.packages("vegan")
}

if(!"ggrepel" %in% rownames(installed.packages())){
  install.packages("ggrepel")
}

suppressPackageStartupMessages({
  library(vegan)
  library(ggrepel)
})

# ------------------------------------------------------------
# 1. Aitchison distance among individual photographs
# ------------------------------------------------------------

photo_clr <- clr_df %>%
  select(
    File,
    Subspecies,
    all_of(class_cols)
  )

photo_clr_matrix <- as.matrix(
  photo_clr[, class_cols]
)

rownames(photo_clr_matrix) <- photo_clr$File

photo_aitchison <- dist(
  photo_clr_matrix,
  method = "euclidean"
)
# ============================================================
# CLEAN NMDS PLOT
# ============================================================

library(ggrepel)

nmds_centroids <- nmds_scores %>%
  group_by(Subspecies) %>%
  summarise(
    NMDS1 = mean(NMDS1),
    NMDS2 = mean(NMDS2),
    .groups = "drop"
  )

# Centroid connections
centroid_pairs <- list(
  c("NIL", "PAL"),
  c("NIL", "SAL"),
  c("PAL", "SAL")
)

nmds_distance_lines <- map_dfr(
  centroid_pairs,
  function(pair){
    
    p1 <- nmds_centroids %>%
      filter(Subspecies == pair[1])
    
    p2 <- nmds_centroids %>%
      filter(Subspecies == pair[2])
    
    tibble(
      Group1 = pair[1],
      Group2 = pair[2],
      x1 = p1$NMDS1,
      y1 = p1$NMDS2,
      x2 = p2$NMDS1,
      y2 = p2$NMDS2,
      Aitchison_distance = aitchison_dist[
        pair[1],
        pair[2]
      ]
    )
  }
)

# ------------------------------------------------------------
# MANUAL LABEL POSITIONS
# These are deliberately separated from one another.
# ------------------------------------------------------------

centroid_labels <- nmds_centroids %>%
  mutate(
    label_x = case_when(
      Subspecies == "NIL" ~ NMDS1 - 1.0,
      Subspecies == "PAL" ~ NMDS1 + 0.9,
      Subspecies == "SAL" ~ NMDS1 + 0.2
    ),
    label_y = case_when(
      Subspecies == "NIL" ~ NMDS2 - 1.0,
      Subspecies == "PAL" ~ NMDS2 + 0.9,
      Subspecies == "SAL" ~ NMDS2 - 1.1
    )
  )

# Distance labels: deliberately put at different positions
# around the centroid triangle.
distance_labels <- tibble(
  Group1 = c(
    "NIL",
    "NIL",
    "PAL"
  ),
  Group2 = c(
    "PAL",
    "SAL",
    "SAL"
  ),
  x = c(
    -0.8,   # NIL-PAL
    -0.9,   # NIL-SAL
    2.8    # PAL-SAL
  ),
  y = c(
    3.0,   # NIL-PAL
    -0.7,   # NIL-SAL
    -0.1    # PAL-SAL
  )
) %>%
  left_join(
    nmds_distance_lines %>%
      select(
        Group1,
        Group2,
        Aitchison_distance
      ),
    by = c(
      "Group1",
      "Group2"
    )
  )

# ------------------------------------------------------------
# PLOT
# ------------------------------------------------------------

p_nmds <- ggplot(
  nmds_scores,
  aes(
    x = NMDS1,
    y = NMDS2,
    colour = Subspecies
  )
) +
  
  # Individual photographs
  geom_point(
    size = 3,
    alpha = 0.55
  ) +
  
  # 95% confidence ellipses
  stat_ellipse(
    aes(
      colour = Subspecies
    ),
    type = "t",
    level = 0.80,
    linewidth = 1,
    linetype = 1
  ) +
  
  # Black lines between centroids
  geom_segment(
    data = nmds_distance_lines,
    aes(
      x = x1,
      y = y1,
      xend = x2,
      yend = y2
    ),
    inherit.aes = FALSE,
    colour = "black",
    linewidth = 1.1
  ) +
  
  # Centroid diamonds
  geom_point(
    data = nmds_centroids,
    aes(
      x = NMDS1,
      y = NMDS2
    ),
    inherit.aes = FALSE,
    shape = 23,
    size = 6,
    fill = "white",
    colour = "black",
    stroke = 1.5
  ) +
  
  # Subspecies labels
  geom_label(
    data = centroid_labels,
    aes(
      x = label_x,
      y = label_y,
      label = Subspecies
    ),
    inherit.aes = FALSE,
    colour = "black",
    fill = "white",
    linewidth = 0.3,
    size = 5,
    fontface = "bold"
  ) +
  
  # Aitchison distance labels
  geom_label(
    data = distance_labels,
    aes(
      x = x,
      y = y,
      label = sprintf(
        "Aitchison = %.3f",
        Aitchison_distance
      )
    ),
    inherit.aes = FALSE,
    colour = "black",
    fill = "white",
    linewidth = 0.3,
    size = 3.8
  ) +
  
  theme_classic(
    base_size = 18
  ) +
  
  labs(
    title = "NMDS ordination of dorsal K8 colour composition",
    subtitle = paste0(
      "Aitchison distance | Stress = ",
      round(
        nmds$stress,
        4
      )
    ),
    x = "NMDS1",
    y = "NMDS2",
    colour = "Subspecies"
  ) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 22
    ),
    plot.subtitle = element_text(
      size = 15
    ),
    axis.title = element_text(
      face = "bold"
    ),
    legend.title = element_text(
      face = "bold"
    )
  )

print(p_nmds)

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "NMDS_Aitchison_K8_centroids.png"
  ),
  p_nmds,
  width = 11,
  height = 8,
  dpi = 900
)


# PCA plot: points + ellipses only

p_pca <- ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    colour = Subspecies
  )
) +
  geom_point(
    size = 3,
    alpha = 0.65
  ) +
  stat_ellipse(
    data = pca_ellipse_data,
    aes(
      x = PC1,
      y = PC2,
      colour = Subspecies,
      group = Subspecies
    ),
    inherit.aes = FALSE,
    type = "t",
    level = 0.80,
    linewidth = 1,
    linetype = 1
  ) +
  scale_colour_manual(
    values = pca_colours[group_order],
    breaks = group_order
  ) +
  theme_classic(
    base_size = 18
  ) +
  labs(
    title = "INWE citizen science dorsal plumage - RGB chromaticity PCA",
    subtitle = paste0(
      "PC1 = ",
      round(variance_explained[1], 1),
      "%; PC2 = ",
      round(variance_explained[2], 1),
      "%"
    ),
    x = paste0(
      "PC1"
    ),
    y = paste0(
      "PC2"
    ),
    colour = "Subspecies"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 22
    ),
    plot.subtitle = element_text(
      size = 20
    ),
    axis.title = element_text(
      face = "bold"
    ),
    legend.title = element_text(
      face = "bold"
    )
  )

print(p_pca)

ggsave(
  file.path(
    OUTDIR,
    "05_plots",
    "PCA_CLR_K8_ellipses_only.png"
  ),
  p_pca,
  width = 11,
  height = 8,
  dpi = 900
)
