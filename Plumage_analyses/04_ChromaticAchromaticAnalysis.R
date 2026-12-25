#specify directories
## declaring AI usage : After many versions and constant imprvisations, code for one image was written, AI help was taken to write codes that looped up the 
## processes having manual labour like opening up images, saving things, combining the tables, clicking three different options and waiting for 15 mins to
##  analyse each image and to extract pixels.
## The backbone of the code is self written taking help of the R documentation
## for each package. Multiple arguments were tried before fixing anything. Still a dynamic process so will be changes.
## search "AI Usage" and the sections are flagged where AI has been used. 

Rooot <- "/mnt/hdd/vishwa/vibhav/plumage"

species_list <- c("Acin", "Alpo", "Arst", "Arsu", "Cypa", "Geci", "Peru", "Poho", "Pyjo", "Rhat", "Zopa")

citi_subdir <- "citizenscience"
palghat_subdir <- "Palaghat_gap"
goa_subdirect <- "Goa_gap"

OUTDIR <- file.path(Rooot, "chromatic_analyses")

# K = 24 is the starting candidate, NOT a value that must be retained.
# Look at the WSS, silhouette, gap-statistis... generated all the possible plots as well why not if it gives some calrifictaion on
# colour-space plots.. note that the dorsal and ventral 
# SO HERE I HAVE DEFINED ALL THE VARIABLES THAT WE WILL KEEP ON CALLING EVERYTIME SOME FUNCTION NEEDS THEM!!.. ALL ARE IN CAPS AS THEY ARE IMPORTANT :)) 
# The L means that it tells R to store the value as integer and not a number
K_FINAL <- c(DORSAL = 24L, VENTRAL = 24L) 
K_DIAG_MAX <- 80L                           # Maximum number of clusters explored in WSS and silhouette diagnostics.
K_COMPARE <- c(16L, 24L, 32L)               # number of palette resolutions used for visual fragmentation comparisons
RUN_GAP_STATISTIC <- FALSE                  # Gap-statistic analysis (from R documentation and Tibshirani et al. (2001))

###Van Belleghem et al. (2018), Hartigan & Wong (1979), Rousseeuw (1987)
K_DIAG_PIXELS_PER_SPECIMEN <- 500L          #Museum analysis... Maximum diagnostic pixels taken from each museum specimen. 
K_DIAG_MAX_PIXELS_PER_SPECIES <- 3000L          # Maximum balanced diagnostic pixels retained per species.
K_WSS_PIXELS_PER_SPECIES <- 1000L             # Maximum pixels per species used for Within-Cluster Sum of Squares (WSS) calculations
K_SILHOUETTE_PIXELS_PER_SPECIES <- 200L       # Maximum pixels per species used for silhouette calculations
K_FRAGMENT_PIXELS_PER_SPECIES <- 500L         # Maximum pixels per species used in colour-space plots.

#PLEASE NOTE, FEEL FREE TO GIVE MORE OPTMIZIATIONS AND HEAVIER OPTIMIZATIONS DEPENDING ON YOUR SYSTEM AND SPECS. 
#NO COMMENTS AS TO WHICH SPECS USE WHAT SETTINGS. 
K_DIAG_NSTART <- 10L                         ### optimising the K means here.  Random initialisations for diagnostic K-means.
K_FINAL_NSTART <- 75L                   # Initialisations for the final weighted palette.
K_FINAL_MAX_ITER <- 500L            # Maximum iterations for final weighted K-means.

### OUT OF PALETTE DETECTIONS.. WHAT IF THE PIXEL ISNT FITTING IN ANY OF THE PALETTE? 
## DONT WORRY I HAVE A SPEERATE WAY TO HANDLE THEM ALL! 

OUTLIER_QUANTILE <- 0.995            # Reference-envelope percentile.       
MIN_CLASS_REFERENCE_N <- 50L        # tHESE many pixels must be there for one reference reference pixels in a class before estimating
                                    #plesae note that this is a veryy arbitary number, 50 but I felt it should be enough for a start.

OOP_MIN_CHROMA <- 5               #MIN OUTLIER CLASSES, classes would exceed this if need be. 
HIGH_OUT_OF_PALETTE_FRACTION <- 0.05    ## Excluding pixels if they dont fit in any of the class.
MASK_THRESHOLD <- 0.5                  # Binary mask threshold after PNG values are normalized to 0-1.
EXCLUDE_EXACT_BLACK <- TRUE  ## excluding the pitch black from analyses (pitch black means VANTA BLACK or perfect 0,0,0 pixel)
MASK_FOREGROUND <- "black" #ofc the black is the mask and the white is the bird in study

# Zero replacement for Aitchison/CLR methods. Keep this explicit and test its
# sensitivity because the choice can affect sparse colour-class compositions.
EPS <- 1e-6

N_PERMUTATIONS <- 999L
NMDS_RANDOM_STARTS <- 50L
RANDOM_SEED <- 123L
IMAGE_PATTERN <- "\\.(png|jpe?g|tiff?)$"

GROUP_ORDER <- c("SPG", "NPG", "SGO", "NGO")
GROUP_COLOURS <- c(
  SPG = "#E69F00",
  NPG = "#56B4E9",
  SGO = "#009E73",
  NGO = "#CC79A7"
)

OOP_COMPONENT_NAMES <- c(
  "OOP_NEUTRAL",                         #Very low-chroma outlier
  "OOP_HUE_RED",                       #Red-direction outlier
  "OOP_HUE_RED_YELLOW",                  ##Red–yellow intermediate
  "OOP_HUE_YELLOW",                 #Yellow-direction outlier
  "OOP_HUE_GREEN_YELLOW",          ##Green–yellow intermediate and so on uk ... # - +a* = red
                                                                                # - −a* = green
                                                                                #- +b* = yellow
                                                                                # - −b* = blue
  "OOP_HUE_GREEN",
  "OOP_HUE_GREEN_BLUE",
  "OOP_HUE_BLUE",
  "OOP_HUE_BLUE_RED"
)

DISTANCE_PAIRS <- list(
  Palaghat = c("NPG", "SPG"),
  Goa = c("NGO", "SGO")
)
########### NOW THAT WE HAVE ALL OUR PARAMTERES IN PLACE, LETS NOW CALL THE LIBRARIES #########

set.seed(123)

#CALLING LIBS... Install if you dont. Conveninenty omitted the step of install.packages("the_package_name")
REQUIRED_PACKAGES <- c(
  "data.table",       # fast reading, grouping and writing of pixel data
  "ggplot2",          # figures
  "farver",           # sRGB <-> CIELAB colour conversion
  "FNN",              # fast nearest-centre assignment
  "WCluster",         # weighted K-means for the museum reference
  "factoextra",       # WSS, silhouette and gap-statistic K diagnostics
  "cluster",          # used by factoextra for silhouette calculations
  "png", "jpeg", "tiff", # image and mask reading
  "ecodive",          # Aitchison distance between photo compositions
  "robCompositions",  # CLR centroids and Aitchison distance between centres
  "ecodist",          # NMDS
  "FactoMineR",       # PCA
  "vegan"             # PERMANOVA and PERMDISP
)
## PLEASE CREATE THE OUTDIR :) 

OUTPUT_FOLDERS <- c(
  "00_raw", "01_reference/DORSAL", "01_reference/VENTRAL", "02_mapping/DORSAL", "02_mapping/VENTRAL", "03_statistics/DORSAL", "03_statistics/VENTRAL", "03_statistics/COMBINED", "03_statistics/CROSS_SPECIES",
  "04_class_interpretation/DORSAL", "04_class_interpretation/VENTRAL", "05_plots/reference/DORSAL", "05_plots/reference/VENTRAL", "05_plots/colour_space/DORSAL", "05_plots/colour_space/VENTRAL",
  "05_plots/ordinations/DORSAL", "05_plots/ordinations/VENTRAL", "05_plots/ALL_SPECIESNMDS"
)

invisible(lapply(c(OUTDIR, file.path(OUTDIR, OUTPUT_FOLDERS)), dir.create, recursive = TRUE))
#### GOOD NOW WE HAVE PARAMETERS NAMED AND DEFINED, LIBRARIES CALLED AND OUTPUT DIRS IN PLACE.. LETS NOW OPEN THE VARIABLES!


# AI USED TO GIVE ME A STRUCTRE FOR OPENING THE FILES AND LOTS OF DEBUGGING IN IF STATEMENTS. 
ALL_MUSEUM <- list()

for (SPECIES in species_list) {
  
  DORSAL_FILES <- list.files(file.path(Rooot, SPECIES), pattern = "full_pixel_DORSAL\\.csv$|full_pixel\\.csv$", recursive = TRUE, full.names = TRUE)
  for (FILE in DORSAL_FILES) {
    DATA <- read.csv(FILE)
    DATA$Species <- SPECIES
    DATA$Patch <- "DORSAL"
    ALL_MUSEUM[[length(ALL_MUSEUM) + 1]] <- DATA
  }
  
  VENTRAL_FILES <- list.files(file.path(Rooot, SPECIES), pattern = "full_pixel_VENTRAL\\.csv$", recursive = TRUE, full.names = TRUE)
  for (FILE in VENTRAL_FILES) {
    DATA <- read.csv(FILE)
    DATA$Species <- SPECIES
    DATA$Patch <- "VENTRAL"
    ALL_MUSEUM[[length(ALL_MUSEUM) + 1]] <- DATA
  }
}
ALL_MUSEUM <- do.call(rbind, ALL_MUSEUM)
dir.create(file.path(OUTDIR, "00_raw"), recursive = TRUE)
write.csv(ALL_MUSEUM, file.path(OUTDIR, "00_raw", "ALL_MUSEUM_PIXELS.csv"), row.names = FALSE)

#---------- All uploaded and variables in place -----------------------------------------------------

### using farver and R documentation for farver (convert_colour), I made a crude structure. Used AI to add debugs and warnings.

MUSEUM <- data.table::fread(file.path(OUTDIR, "00_raw", "ALL_MUSEUM_PIXELS.csv"))
MUSEUM <- MUSEUM[R != 0 | G != 0 | B != 0]
MUSEUM[, Specimen := sub("_(DORSAL|VENTRAL)(_standardized)?$", "", tools::file_path_sans_ext(basename(Image)), ignore.case = TRUE)]
MUSEUM[, `:=`(L_star = NA_real_, a_star = NA_real_, b_star = NA_real_)]

for (START in seq.int(1L, nrow(MUSEUM), by = 250000L)) {                                                                   ## AI USAGE in this step. wasnt able to figure out the for statement
  END <- min(START + 249999L, nrow(MUSEUM))
  LAB <- farver::convert_colour(as.matrix(MUSEUM[START:END, .(R, G, B)]), from = "rgb", to = "lab", white_from = "D65")   ## DOCUMENTATION OF CIELAB, simple just load the data as matrix and apply convert color fucntion on it. 
  MUSEUM[START:END, `:=`(L_star = LAB[, 1], a_star = LAB[, 2], b_star = LAB[, 3])]
}

COMPACT <- MUSEUM[, .(Pixel_Count = .N, R_mean = mean(R), G_mean = mean(G), B_mean = mean(B)), by = .(Species, Patch, Specimen, a_star, b_star)]
COMPACT[, Specimen_pixels := sum(Pixel_Count), by = .(Species, Patch, Specimen)]
COMPACT[, N_specimens := data.table::uniqueN(Specimen), by = .(Species, Patch)]
COMPACT[, Fit_Weight := Pixel_Count / Specimen_pixels / N_specimens]
WEIGHTED_COORDINATES <- COMPACT[, .(Fit_Weight = sum(Fit_Weight), R_mean = weighted.mean(R_mean, Fit_Weight), G_mean = weighted.mean(G_mean, Fit_Weight), B_mean = weighted.mean(B_mean, Fit_Weight)), by = .(Patch, a_star, b_star)]
DIAGNOSTIC <- MUSEUM[, .SD[sample.int(.N, min(.N, K_DIAG_PIXELS_PER_SPECIMEN))], by = .(Species, Patch, Specimen)]
DIAGNOSTIC <- DIAGNOSTIC[, .SD[sample.int(.N, min(.N, K_DIAG_MAX_PIXELS_PER_SPECIES))], by = .(Species, Patch)]

##### cool now we have CIELab data from RGB lets do the K means clustering ###########

# factoextra provides the standard WSS and silhouette diagnostics. We use the
# balanced diagnostic sample, not the full multi-million-pixel table.

plot_k_diagnostics <- function(DIAGNOSTIC, PATCH) {
  
  DIAGNOSTIC <- DIAGNOSTIC[Patch == PATCH]
  
  WSS_DATA <- DIAGNOSTIC[, .SD[sample.int(.N, min(.N, K_WSS_PIXELS_PER_SPECIES))], by = Species]
  SIL_DATA <- DIAGNOSTIC[, .SD[sample.int(.N, min(.N, K_SILHOUETTE_PIXELS_PER_SPECIES))], by = Species]
  
  X_WSS <- as.matrix(WSS_DATA[, .(a_star, b_star)])
  X_SIL <- as.matrix(SIL_DATA[, .(a_star, b_star)])
  
  K_WSS_MAX <- min(K_DIAG_MAX, nrow(unique(as.data.frame(X_WSS))) - 1L)
  K_SIL_MAX <- min(K_DIAG_MAX, nrow(unique(as.data.frame(X_SIL))) - 1L)
  
  # WSS plot
  P_WSS <- factoextra::fviz_nbclust(
    X_WSS, stats::kmeans, method = "wss",
    k.max = K_WSS_MAX, nstart = K_DIAG_NSTART
  ) +
    ggplot2::geom_vline(xintercept = K_FINAL[[PATCH]], linetype = "dashed") +
    ggplot2::labs(title = paste(PATCH, "WSS"), x = "Number of clusters (K)", y = "Within-cluster sum of squares")
  
  # Silhouette plot
  P_SIL <- factoextra::fviz_nbclust(
    X_SIL, stats::kmeans, method = "silhouette",
    k.max = K_SIL_MAX, nstart = K_DIAG_NSTART
  ) +
    ggplot2::geom_vline(xintercept = K_FINAL[[PATCH]], linetype = "dashed") +
    ggplot2::labs(title = paste(PATCH, "Silhouette"), x = "Number of clusters (K)", y = "Average silhouette width")
  
  # Save plots
  ggplot2::ggsave(file.path(OUTDIR, "05_plots/reference", PATCH, paste0(PATCH, "_WSS.png")), P_WSS, width = 8, height = 6, dpi = 400)
  ggplot2::ggsave(file.path(OUTDIR, "05_plots/reference", PATCH, paste0(PATCH, "_Silhouette.png")), P_SIL, width = 8, height = 6, dpi = 400)
  
  # Optional gap statistic
  if (RUN_GAP_STATISTIC) {
    P_GAP <- factoextra::fviz_nbclust(
      X_WSS, stats::kmeans, method = "gap_stat",
      k.max = min(K_WSS_MAX, 40L), nboot = 50
    )
    
    ggplot2::ggsave(file.path(OUTDIR, "05_plots/reference", PATCH, paste0(PATCH, "_Gap_statistic.png")), P_GAP, width = 8, height = 6, dpi = 400)
  }
}


# COMPARE K = 16, 24 AND 32.......

plot_candidate_colour_space <- function(DIAGNOSTIC, PATCH, K) {
  
  DATA <- DIAGNOSTIC[Patch == PATCH][, .SD[sample.int(.N, min(.N, K_FRAGMENT_PIXELS_PER_SPECIES))], by = Species]
  
  X <- as.matrix(DATA[, .(a_star, b_star)])
  
  FIT <- stats::kmeans(X, centers = K, nstart = K_DIAG_NSTART, iter.max = 300)

### AI USAGE FOR PLOTTING AND MAKING THINGS NEATER AND CLEANER AND TO SAVE THE PLOTS ####   
  PLOT_DATA <- data.table::data.table(
    a_star = X[, 1],
    b_star = X[, 2],
    Cluster = factor(FIT$cluster)
  )
  
  CENTRES <- as.data.frame(FIT$centers)
  
  P <- ggplot2::ggplot(PLOT_DATA, ggplot2::aes(a_star, b_star, colour = Cluster)) +
    ggplot2::geom_point(size = 0.5, alpha = 0.4) +
    ggplot2::geom_point(data = CENTRES, ggplot2::aes(a_star, b_star), inherit.aes = FALSE, shape = 4, size = 3, colour = "black") +
    ggplot2::coord_equal() +
    ggplot2::theme_classic() +
    ggplot2::labs(title = paste(PATCH, "Colour space K =", K), x = "CIELAB a*", y = "CIELAB b*", colour = "Class")
  
  ggplot2::ggsave(
    file.path(OUTDIR, "05_plots/colour_space", PATCH, paste0(PATCH, "_K", K, ".png")),
    P, width = 8, height = 7, dpi = 400
  )
}



### RUN ALL DIAGNOSTICS AND COLOUR-SPACE PLOTS. 

for (PATCH in c("DORSAL", "VENTRAL")) {
  plot_k_diagnostics(DIAGNOSTIC, PATCH)
  for (K in K_COMPARE) {
    plot_candidate_colour_space(DIAGNOSTIC, PATCH, K)
  }
}

############ now that k means analysis is completed, ...

# FIT THE FINAL UNIVERSAL COLOUR PALETTE
# Package: WCluster
# Function: Wkmeans()
# Performs weighted K-means using species/specimen-balanced weights.
### AI used to add the other parameters, seed information and CENTERS.

fit_universal_palette <- function(PATCH) {
  
  K <- K_FINAL[[PATCH]]
  
  WEIGHTED <- WEIGHTED_COORDINATES[Patch == PATCH]
  COMPACT_PATCH <- COMPACT[Patch == PATCH]
  DIAGNOSTIC_PATCH <- DIAGNOSTIC[Patch == PATCH]
  
  FIT <- WCluster::Wkmeans(
    dataset = as.matrix(WEIGHTED[, .(a_star, b_star)]),
    k = K,
    obs.weights = WEIGHTED$Fit_Weight,
    num.init = K_FINAL_NSTART,
    max.iterations = K_FINAL_MAX_ITER,
    seed = RANDOM_SEED
  )
  
  CENTRES <- as.matrix(FIT[["Cluster Centers"]])
  colnames(CENTRES) <- c("a_star", "b_star")
  
  
# ASSIGN MUSEUM COLOURS TO PALETTE CLASSES
# Package: FNN... kind of a nearest neighbour analayses as we do in netwrok sciences, except here quantitatively.
# Function: get.knnx()
# Assigns each museum colour to its nearest palette centre.
  
  NN <- FNN::get.knnx(
    data = CENTRES,
    query = as.matrix(COMPACT_PATCH[, .(a_star, b_star)]),
    k = 1
  )
  
  COMPACT_PATCH[, Kmeans_Class := as.integer(NN$nn.index[, 1])]

  SWATCHES <- COMPACT_PATCH[, .(
    R = round(weighted.mean(R_mean, Fit_Weight)),
    G = round(weighted.mean(G_mean, Fit_Weight)),
    B = round(weighted.mean(B_mean, Fit_Weight)),
    Weighted_pixel_support = sum(Fit_Weight)
  ), by = Kmeans_Class]
  
  PALETTE <- data.table::data.table(
    Kmeans_Class = seq_len(K),
    a_star = CENTRES[, 1],
    b_star = CENTRES[, 2]
  )
  
  PALETTE <- merge(PALETTE, SWATCHES, by = "Kmeans_Class", all.x = TRUE)
  
  PALETTE[, Class := sprintf("Class_%02d", Kmeans_Class)]
  PALETTE[, Hex := grDevices::rgb(R, G, B, maxColorValue = 255)]
  
#CALCULATE CLASS LIGHTNESS FOR PALETTE DISPLAY
# Package: farver
# Function: convert_colour()
# Converts the representative RGB colours into CIELAB.
  
  DISPLAY_LAB <- farver::convert_colour(
    as.matrix(PALETTE[, .(R, G, B)]),
    from = "rgb",
    to = "lab",
    white_from = "D65"
  )
  
  PALETTE[, Display_L_star := DISPLAY_LAB[, 1]]
  
  
# 4. CALCULATE OUT-OF-PALETTE THRESHOLDS                      #### whole section written using AI. Couldnt implement the out of palette measures as it gets complicated to 
                                                           ## nest the two analyses.. one main and other out of palette..
# Package: FNN
# Function: get.knnx()
# Package: stats
# Function: quantile()
# Measures distances between diagnostic museum colours and
# their nearest palette centres.
  
  DIAG_NN <- FNN::get.knnx(
    data = CENTRES,
    query = as.matrix(DIAGNOSTIC_PATCH[, .(a_star, b_star)]),
    k = 1
  )
  
  DIAGNOSTIC_PATCH[, `:=`(
    Kmeans_Class = as.integer(DIAG_NN$nn.index[, 1]),
    Distance = as.numeric(DIAG_NN$nn.dist[, 1])
  )]
  
  GLOBAL_THRESHOLD <- as.numeric(stats::quantile(
    DIAGNOSTIC_PATCH$Distance,
    probs = OUTLIER_QUANTILE,
    names = FALSE,
    type = 8
  ))
  
  THRESHOLDS <- data.table::data.table(
    Kmeans_Class = seq_len(K),
    Delta_ab_threshold = GLOBAL_THRESHOLD
  )
  
  for (CLASS in seq_len(K)) {
    
    DISTANCES <- DIAGNOSTIC_PATCH[Kmeans_Class == CLASS, Distance]
    
    if (length(DISTANCES) >= MIN_CLASS_REFERENCE_N) {
      THRESHOLDS[Kmeans_Class == CLASS, Delta_ab_threshold :=
                   as.numeric(stats::quantile(
                     DISTANCES,
                     probs = OUTLIER_QUANTILE,
                     names = FALSE,
                     type = 8
                   ))
      ]
    }
  }
  
  THRESHOLDS[, Class := sprintf("Class_%02d", Kmeans_Class)]
  
  

# DRAW THE UNIVERSAL PALETTE
# Package: ggplot2
# Functions: ggplot(), geom_tile(), scale_fill_manual(),
# theme_void(), ggsave(
  
  PALETTE_PLOT <- data.table::copy(PALETTE)
  
  PALETTE_PLOT[, Class := factor(
    Class,
    levels = Class[order(Display_L_star)]
  )]
  
  P_PALETTE <- ggplot2::ggplot(
    PALETTE_PLOT,
    ggplot2::aes(Class, 1, fill = Class)
  ) +
    ggplot2::geom_tile(width = 0.92, height = 0.8) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(PALETTE_PLOT$Hex, as.character(PALETTE_PLOT$Class))
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, colour = "black"),
      legend.position = "none"
    ) +
    ggplot2::labs(
      title = paste("Universal", PATCH, "palette (K =", K, ")")
    )
  
  ggplot2::ggsave(
    file.path(OUTDIR, "05_plots/reference", PATCH, paste0("UNIVERSAL_", PATCH, "_palette_K", K, ".png")),
    P_PALETTE,
    width = max(10, K * 0.35),
    height = 4.5,
    dpi = 400,
    bg = "white"
  )
  
# SAVE PALETTE AND THRESHOLDS
  
  data.table::fwrite(
    PALETTE,
    file.path(OUTDIR, "01_reference", PATCH, paste0("UNIVERSAL_", PATCH, "_PALETTE.csv"))
  )
  data.table::fwrite(
    THRESHOLDS,
    file.path(OUTDIR, "01_reference", PATCH, paste0("UNIVERSAL_", PATCH, "_THRESHOLDS.csv"))
  )

  list(
    patch = PATCH,
    K = K,
    centres = CENTRES,
    thresholds = stats::setNames(THRESHOLDS$Delta_ab_threshold, THRESHOLDS$Class),
    palette = PALETTE,
    class_cols = c(PALETTE$Class, OOP_COMPONENT_NAMES)
  )
}


###  FIT BOTH PALETTES

palette_dorsal <- fit_universal_palette("DORSAL")
palette_ventral <- fit_universal_palette("VENTRAL")
PALETTES <- list(
  DORSAL = palette_dorsal,
  VENTRAL = palette_ventral
)
##------------------------------------------------!--------------now mapping the pixels.--------

# READ CITIZEN-SCIENCE PHOTOGRAPHS AND THEIR IMAGEJ MASKS

# READ CITIZEN-SCIENCE RGB PHOTOGRAPHS
# Packages:
# png::readPNG() - reads PNG images
# jpeg::readJPEG() - reads JPEG images
# tiff::readTIFF() - reads TIFF images

read_rgb_image <- function(PATH) {
  
  EXT <- tolower(tools::file_ext(PATH))
  
  IMAGE <- switch(
    EXT,
    png = png::readPNG(PATH),
    jpg = jpeg::readJPEG(PATH),
    jpeg = jpeg::readJPEG(PATH),
    tif = tiff::readTIFF(PATH),
    tiff = tiff::readTIFF(PATH)
  )
  
  ALPHA <- if (dim(IMAGE)[3] == 4L) {
    IMAGE[, , 4]
  } else {
    matrix(1, nrow(IMAGE), ncol(IMAGE))
  }
  
  list(
    rgb = IMAGE[, , 1:3, drop = FALSE],
    alpha = ALPHA
  )
}


# READ DORSAL AND VENTRAL MASKS
# Package: png
# Function: readPNG()
# Reads the binary mask as a matrix.

read_mask_image <- function(PATH) {
  png::readPNG(PATH)
}


# CREATE CITIZEN-SCIENCE PHOTO MANIFEST           AI USAGE FOR FOR LOOPS AND LOOPING UP THE CODES. 
# Packages:
# tools::file_path_sans_ext() - removes file extensions
# base::list.files() - finds photographs
# data.table::data.table() - creates manifest rows
# data.table::rbindlist() - combines all rows
# data.table::fwrite() - saves the manifest

GAP_FOLDERS <- c(
  Palaghat = palghat_subdir, Goa = goa_subdirect
)

MANIFEST_ROWS <- list()

for (SPECIES in species_list) {
  
  for (GAP in names(GAP_FOLDERS)) {
    
    FOLDER <- file.path(
      Rooot, SPECIES, citi_subdir, GAP_FOLDERS[[GAP]]
    )
    
    IMAGE_FILES <- list.files(
      FOLDER,
      pattern = IMAGE_PATTERN,
      full.names = TRUE,
      ignore.case = TRUE
    )
    
    for (IMAGE_FILE in IMAGE_FILES) {
      
      PHOTO_ID <- sub(
        "_RGB$", "",
        tools::file_path_sans_ext(basename(IMAGE_FILE)),
        ignore.case = TRUE
      )
      
      GROUP <- substr(toupper(PHOTO_ID), 1, 3)
      
      SIDE <- c(
        SPG = "South",
        NPG = "North",
        SGO = "South",
        NGO = "North"
      )[GROUP]
      
      MANIFEST_ROWS[[length(MANIFEST_ROWS) + 1]] <- data.table::data.table(
        Species = SPECIES,
        Photo_ID = PHOTO_ID,
        Gap = GAP,
        Group = GROUP,
        Side = SIDE,
        Image_File = IMAGE_FILE,
        Dorsal_Mask = file.path(
          FOLDER, "DORSAL_MASKS",
          paste0(PHOTO_ID, "_DORSAL_MASK.png")
        ),
        Ventral_Mask = file.path(
          FOLDER, "VENTRAL_MASKS",
          paste0(PHOTO_ID, "_VENTRAL_MASK.png")
        )
      )
    }
  }
}

##SAVE THE MANIFEST
MANIFEST <- data.table::rbindlist(MANIFEST_ROWS)

data.table::fwrite(MANIFEST, file.path(OUTDIR, "00_raw", "citizen_photo_mask_manifest.csv")
                   
)

## Now the mapping part, The mapping is done per photograph and per pixels. Pixels dont lose their identity, just the context is 
#MAP ONE CITIZEN-SCIENCE PHOTOGRAPH
#Packages
#farver::convert_colour() - RGB to CIELAB and CIELAB to LCh
#FNN::get.knnx() - nearest palette-centre assignment
#data.table::data.table() - store photo metadata

map_one_photo <- function(ROW, PATCH, PALETTE_OBJ) {
  
  # Read photograph and mask
  IMAGE <- read_rgb_image(ROW$Image_File)
  MASK_FILE <- if (PATCH == "DORSAL") ROW$Dorsal_Mask else ROW$Ventral_Mask
  MASK <- read_mask_image(MASK_FILE)
  
  # Select white bird pixels and remove transparent pixels
  KEEP <- if (MASK_FOREGROUND == "white") MASK >= MASK_THRESHOLD else MASK < MASK_THRESHOLD
  KEEP <- KEEP & IMAGE$alpha > 0.5
  
  RGB <- cbind(IMAGE$rgb[, , 1][KEEP], IMAGE$rgb[, , 2][KEEP], IMAGE$rgb[, , 3][KEEP])
  RGB <- RGB[complete.cases(RGB), , drop = FALSE] * 255
  N_MASKED <- nrow(RGB)
  
  # Remove exact black pixels
  BLACK <- rowSums(RGB == 0) == 3L
  N_BLACK <- sum(BLACK)
  if (EXCLUDE_EXACT_BLACK) RGB <- RGB[!BLACK, , drop = FALSE]
  N_COLOUR <- nrow(RGB)
  
  # Convert RGB to CIELAB using farver
  LAB <- farver::convert_colour(RGB, from = "rgb", to = "lab", white_from = "D65")
  AB <- LAB[, 2:3, drop = FALSE]
  
  # Assign pixels to nearest museum palette class using FNN
  NN <- FNN::get.knnx(data = PALETTE_OBJ$centres, query = AB, k = 1)
  CLASS <- as.integer(NN$nn.index[, 1])
  DISTANCE <- as.numeric(NN$nn.dist[, 1])
  
  # Identify out-of-palette pixels
  OUTLIER <- DISTANCE > PALETTE_OBJ$thresholds[CLASS]
  
  # Convert CIELAB to LCh using farver
  LCH <- farver::convert_colour(LAB, from = "lab", to = "lch", white_from = "D65")
  CHROMA <- LCH[, 2]
  HUE <- LCH[, 3]
  
  # Assign out-of-palette pixels to neutral or eight hue sectors
  COMPONENT <- CLASS
  NEUTRAL <- OUTLIER & CHROMA < OOP_MIN_CHROMA
  DIRECTIONAL <- OUTLIER & CHROMA >= OOP_MIN_CHROMA
  COMPONENT[NEUTRAL] <- PALETTE_OBJ$K + 1L
  HUE_SECTOR <- floor(((HUE[DIRECTIONAL] + 22.5) %% 360) / 45) + 1L
  COMPONENT[DIRECTIONAL] <- PALETTE_OBJ$K + HUE_SECTOR + 1L
  
  # Calculate proportions of all palette and OOP components
  COUNTS <- tabulate(COMPONENT, nbins = length(PALETTE_OBJ$class_cols))
  PROPORTIONS <- as.list(stats::setNames(COUNTS / sum(COUNTS), PALETTE_OBJ$class_cols))
  
  # Store photograph metadata and colour proportions
  METADATA <- data.table::data.table(Species = ROW$Species, Photo_ID = ROW$Photo_ID, Sample_ID = paste(ROW$Species, ROW$Photo_ID, sep = "__"), Group = ROW$Group, Gap = ROW$Gap, Side = ROW$Side, Patch = PATCH, Image_File = ROW$Image_File, Mask_File = MASK_FILE, N_masked_pixels = N_MASKED, N_exact_black_pixels = N_BLACK, N_nonblack_colour_pixels = N_COLOUR, N_out_of_palette_pixels = sum(OUTLIER), Out_of_palette_fraction = mean(OUTLIER), Mean_nearest_Delta_ab = mean(DISTANCE))
  
  cbind(METADATA, data.table::as.data.table(PROPORTIONS))
}

# now, MAP ALL PHOTOGRAPHS FOR ONE PATCH
# Packages:
# data.table::rbindlist() - combine photo compositions
# data.table::fwrite() - save composition CSV

map_one_patch <- function(PATCH, PALETTE_OBJ) {
  
  # Select photographs with available matching masks
  FILES <- if (PATCH == "DORSAL") MANIFEST[Group %in% GROUP_ORDER & file.exists(Dorsal_Mask)] else MANIFEST[Group %in% GROUP_ORDER & file.exists(Ventral_Mask)]
  
  # Map all photographs using the frozen museum palette
  MAPPED <- data.table::rbindlist(lapply(seq_len(nrow(FILES)), function(i) map_one_photo(FILES[i], PATCH, PALETTE_OBJ)))
  
  # Save all photo compositions
  data.table::fwrite(MAPPED, file.path(OUTDIR, "02_mapping", PATCH, paste0("ALL_SPECIES_", PATCH, "_compositions.csv")))
  
  MAPPED
}

composition_dorsal <- map_one_patch("DORSAL", palette_dorsal)
composition_ventral <- map_one_patch("VENTRAL", palette_ventral)


# NOw finally the part which gives to the distances : CALCULATE POPULATION CENTROIDS AND AITCHISON DISTANCES
# ecodive::aitchison() calculates the pairwise photo-level distance matrix.
# robCompositions::cenLR() and cenLRinv() are used for population centroids.
# robCompositions::aDist() then calculates the Aitchison distance between the
# two population-centroid compositions.
# 1. CALCULATE POPULATION CENTROIDS
# Package: robCompositions
# cenLR( - CLR transformation
# cenLRinv() - inverse CLR transformation
# Package: data.table
# rbindlist( - combine population records
# fwrite() - save centroid coordinates

### AI USAGE TO LOOP UP THE CODES 

make_population_centroids <- function(COMPOSITION, PALETTE_OBJ, PATCH) {
  
  if (!nrow(COMPOSITION)) return(NULL)
  
  # Convert photo proportions into CLR coordinates
  P <- as.matrix(COMPOSITION[, ..PALETTE_OBJ$class_cols])
  rownames(P) <- COMPOSITION$Sample_ID
  CLR <- as.matrix(robCompositions::cenLR(P + EPS)$x.clr)
  
  # Calculate mean CLR coordinates for each species and population
  GROUPS <- unique(COMPOSITION[, .(Species, Gap, Group, Side)])
  META_ROWS <- list()
  CLR_ROWS <- list()
  COMP_ROWS <- list()
  
  for (i in seq_len(nrow(GROUPS))) {
    
    IDX <- which(COMPOSITION$Species == GROUPS$Species[i] & COMPOSITION$Gap == GROUPS$Gap[i] & COMPOSITION$Group == GROUPS$Group[i])
    
    MEAN_CLR <- colMeans(CLR[IDX, , drop = FALSE])
    CENTROID <- as.numeric(robCompositions::cenLRinv(matrix(MEAN_CLR, nrow = 1)))
    KEY <- paste(GROUPS$Species[i], GROUPS$Gap[i], GROUPS$Group[i], sep = "__")
    
    META_ROWS[[i]] <- data.table::data.table(Species = GROUPS$Species[i], Gap = GROUPS$Gap[i], Group = GROUPS$Group[i], Side = GROUPS$Side[i], Patch = PATCH, N_photos = length(IDX), Population_Key = KEY)
    CLR_ROWS[[i]] <- MEAN_CLR
    COMP_ROWS[[i]] <- CENTROID
  }
  
  # Combine population centroids
  META <- data.table::rbindlist(META_ROWS)
  CENTROID_CLR <- do.call(rbind, CLR_ROWS)
  CENTROID_COMP <- do.call(rbind, COMP_ROWS)
  
  rownames(CENTROID_CLR) <- META$Population_Key
  rownames(CENTROID_COMP) <- META$Population_Key
  colnames(CENTROID_CLR) <- PALETTE_OBJ$class_cols
  colnames(CENTROID_COMP) <- PALETTE_OBJ$class_cols
  
  # Save population CLR coordinates
  data.table::fwrite(data.table::as.data.table(cbind(META, as.data.frame(CENTROID_CLR, check.names = FALSE))), file.path(OUTDIR, "03_statistics", PATCH, paste0(PATCH, "_population_centroid_CLR_coordinates.csv")))
  
  list(metadata = META, clr = CENTROID_CLR, composition = CENTROID_COMP, photo_composition = P, photo_metadata = COMPOSITION[, .(Species, Photo_ID, Sample_ID, Group, Gap, Side, Patch)])
}


# CALCULATE AITCHISON DISTANCES BETWEEN POPULATIONS
# Package: robCompositions
# aDist() Aitchison distance between two compositions

calculate_patch_centroid_distances <- function(POPULATION, PATCH) {
  
  if (is.null(POPULATION)) return(list(distances = data.table::data.table(), contributions = data.table::data.table()))
  
  META <- POPULATION$metadata
  DISTANCE_ROWS <- list()
  CONTRIBUTION_ROWS <- list()
  
  for (SPECIES in unique(META$Species)) {
    for (GAP_NAME in names(DISTANCE_PAIRS)) {
      
      PAIR <- DISTANCE_PAIRS[[GAP_NAME]]
      
      I1 <- which(META$Species == SPECIES & META$Gap == GAP_NAME & META$Group == PAIR[1])
      I2 <- which(META$Species == SPECIES & META$Gap == GAP_NAME & META$Group == PAIR[2])
      
      if (!length(I1) || !length(I2)) next
      
      # Calculate Aitchison distance using robCompositions
      DISTANCE <- as.numeric(robCompositions::aDist(POPULATION$composition[I1, ], POPULATION$composition[I2, ]))
      
      # Calculate contribution of each palette component
      DELTA <- as.numeric(POPULATION$clr[I1, ] - POPULATION$clr[I2, ])
      names(DELTA) <- colnames(POPULATION$clr)
      SQUARED <- DELTA^2
      
      DISTANCE_ROWS[[length(DISTANCE_ROWS) + 1L]] <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP_NAME, Group1 = PAIR[1], Group2 = PAIR[2], N1 = META$N_photos[I1], N2 = META$N_photos[I2], Aitchison_centroid_distance = DISTANCE)
      
      CONTRIBUTION_ROWS[[length(CONTRIBUTION_ROWS) + 1L]] <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP_NAME, Comparison = paste(PAIR, collapse = " vs "), Component = names(SQUARED), Delta_CLR = DELTA, Squared_Difference = SQUARED, Contribution_percent = if (sum(SQUARED) > 0) 100 * SQUARED / sum(SQUARED) else NA_real_)
    }
  }
  
  list(distances = data.table::rbindlist(DISTANCE_ROWS, fill = TRUE), contributions = data.table::rbindlist(CONTRIBUTION_ROWS, fill = TRUE))
}


#CALCULATE THE CETNROIDS FROM NORTH VS SOUTH POPS IN DORSAL AND VENTRAL REGIONS
population_d <- make_population_centroids(composition_dorsal, palette_dorsal, "DORSAL")
population_v <- make_population_centroids(composition_ventral, palette_ventral, "VENTRAL")

#CALUCLATE THE DISTACNES.. res = results 
res_d <- calculate_patch_centroid_distances(population_d, "DORSAL")
res_v <- calculate_patch_centroid_distances(population_v, "VENTRAL")


# 5. SAVE DISTANCES AND CLASS CONTRIBUTIONS
# Package: data.table
# fwrite() - export CSV files
data.table::fwrite(res_d$distances, file.path(OUTDIR, "03_statistics/DORSAL", "DORSAL_Aitchison_distances_by_species_and_gap.csv"))
data.table::fwrite(res_d$contributions, file.path(OUTDIR, "04_class_interpretation/DORSAL", "DORSAL_Aitchison_class_contributions_by_species.csv"))

# a check for results there or not... 
#if (nrow(res_v$distances)) {
 # data.table::fwrite(res_v$distances, file.path(OUTDIR, "03_statistics/VENTRAL", "VENTRAL_Aitchison_distances_by_species_and_gap.csv"))
  #data.table::fwrite(res_v$contributions, file.path(OUTDIR, "04_class_interpretation/VENTRAL", "VENTRAL_Aitchison_class_contributions_by_species.csv"))
#}

##### VISUALISATION OF THE DISTANCES USING NMDS
# pLOT INDIVIDUAL NMDS AND PCA
# Package: ggplot2
# Functions: ggplot(), geom_point(), geom_segment(), ggsave()

plot_pair_ordination <- function(SCORES, METHOD, TITLE, DISTANCE, EXTRA_TEXT) {
  CENTROIDS <- SCORES[, .(Axis1 = mean(Axis1), Axis2 = mean(Axis2)), by = Group]
  LINE <- data.frame(x = CENTROIDS$Axis1[1], y = CENTROIDS$Axis2[1], xend = CENTROIDS$Axis1[2], yend = CENTROIDS$Axis2[2])
  SUBTITLE <- paste(c(if (is.finite(DISTANCE)) paste("Full-space Aitchison distance =", round(DISTANCE, 3)), EXTRA_TEXT), collapse = " | ")
  ggplot2::ggplot(SCORES, ggplot2::aes(Axis1, Axis2, colour = Group)) +
    ggplot2::geom_segment(data = LINE, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = "grey40", linewidth = 0.8) +
    ggplot2::geom_point(size = 2.7, alpha = 0.85) +
    ggplot2::geom_point(data = CENTROIDS, ggplot2::aes(Axis1, Axis2, colour = Group), inherit.aes = FALSE, shape = 24, fill = "white", size = 5) +
    ggplot2::scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), legend.position = "bottom") +
    ggplot2::labs(title = TITLE, subtitle = SUBTITLE, x = if (METHOD == "PCA") "PC1" else "NMDS1", y = if (METHOD == "PCA") "PC2" else "NMDS2", colour = "Population")
}

# 2. PHOTO-LEVEL AITCHISON DISTANCES, PERMANOVA, PERMDISP,
# NMDS AND PCA
#
# Packages:
# ecodive::aitchison() - photo-level Aitchison distance matrix
# vegan::adonis2() - PERMANOVA
# vegan::betadisper() - group dispersion
# vegan::permutest() - PERMDISP significance test
# ecodist::nmds()  - NMDS
# ecodist::nmds.min()   - minimum-stress configuration
# robCompositions::cenLR()  - CLR transformation
# FactoMineR::PCA() - PCA
# ggplot2 - ordination plots
# FINALLY,.. data.table::fwrite()- save results


run_patch_species_ordinations <- function(COMPOSITION, PALETTE_OBJ, PATCH) {
  
  META <- COMPOSITION[, .(Species, Photo_ID, Sample_ID, Group, Gap, Side)]
  P_ALL <- as.matrix(COMPOSITION[, ..PALETTE_OBJ$class_cols])
  rownames(P_ALL) <- META$Sample_ID
  
  ALL_SCORES <- list()
  ALL_SUMMARIES <- list()
  
  for (SPECIES in species_list) {
    for (GAP_NAME in names(DISTANCE_PAIRS)) {
      
      PAIR <- DISTANCE_PAIRS[[GAP_NAME]]
      IDX <- which(META$Species == SPECIES & META$Gap == GAP_NAME & META$Group %in% PAIR)
      
      if (length(IDX) < 4L || !all(PAIR %in% META$Group[IDX])) next
      
      META_SUB <- META[IDX]
      META_SUB[, Group := factor(Group, levels = PAIR)]
      P_SUB <- P_ALL[IDX, , drop = FALSE]
      
      # Photo-level Aitchison distance
      PHOTO_DISTANCE <- ecodive::aitchison(P_SUB, margin = 1, pseudocount = EPS)
      
      # PERMANOVA
      PERMA <- vegan::adonis2(PHOTO_DISTANCE ~ Group, data = as.data.frame(META_SUB), permutations = N_PERMUTATIONS)
      
      # PERMDISP
      PERMDISP_F <- NA_real_
      PERMDISP_P <- NA_real_
      
      if (all(table(META_SUB$Group) >= 2L)) {
        DISPERSION <- vegan::betadisper(PHOTO_DISTANCE, group = META_SUB$Group, type = "centroid")
        DISP_TEST <- vegan::permutest(DISPERSION, permutations = N_PERMUTATIONS)
        PERMDISP_F <- DISP_TEST$tab[1, "F"]
        PERMDISP_P <- DISP_TEST$tab[1, "Pr(>F)"]
      }
      
      # Full-dimensional population-centroid Aitchison distance
      DISTANCE_TABLE <- if (PATCH == "DORSAL") res_d$distances else res_v$distances
      DISTANCE_ROW <- DISTANCE_TABLE[Species == SPECIES & Gap == GAP_NAME]
      CENTROID_DISTANCE <- if (nrow(DISTANCE_ROW)) DISTANCE_ROW$Aitchison_centroid_distance[1] else NA_real_
      
      PLOT_DIR <- file.path(OUTDIR, "05_plots/ordinations", PATCH, SPECIES)
      dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
      
      # NMDS using ecodist
      set.seed(RANDOM_SEED)
      NMDS_FIT <- ecodist::nmds(PHOTO_DISTANCE, mindim = 2, maxdim = 2, nits = NMDS_RANDOM_STARTS, maxit = 500)
      NMDS_SCORES <- ecodist::nmds.min(NMDS_FIT, dims = 2)
      NMDS_STRESS <- attr(NMDS_SCORES, "stress")
      
      NMDS_DATA <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP_NAME, Photo_ID = META_SUB$Photo_ID, Sample_ID = META_SUB$Sample_ID, Group = META_SUB$Group, Method = "NMDS", Axis1 = NMDS_SCORES[, 1], Axis2 = NMDS_SCORES[, 2])
      
      P_NMDS <- plot_pair_ordination(NMDS_DATA, "NMDS", paste(SPECIES, PATCH, GAP_NAME, "NMDS"), CENTROID_DISTANCE, paste("Stress =", round(NMDS_STRESS, 4)))
      
      ggplot2::ggsave(file.path(PLOT_DIR, paste0(SPECIES, "_", PATCH, "_", GAP_NAME, "_NMDS.png")), P_NMDS, width = 8, height = 7, dpi = 400, bg = "white")
      
      ALL_SCORES[[length(ALL_SCORES) + 1L]] <- NMDS_DATA
      
      # PCA using CLR-transformed compositions
      CLR_MATRIX <- robCompositions::cenLR(P_SUB + EPS)$x.clr
      KEEP <- apply(CLR_MATRIX, 2, stats::sd) > 0
      PCA_FIT <- FactoMineR::PCA(as.data.frame(CLR_MATRIX[, KEEP, drop = FALSE]), scale.unit = FALSE, graph = FALSE, ncp = 2)
      
      PCA_SCORES <- PCA_FIT$ind$coord[, 1:2, drop = FALSE]
      VARIANCE <- PCA_FIT$eig[1:2, 2]
      
      PCA_DATA <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP_NAME, Photo_ID = META_SUB$Photo_ID, Sample_ID = META_SUB$Sample_ID, Group = META_SUB$Group, Method = "PCA", Axis1 = PCA_SCORES[, 1], Axis2 = PCA_SCORES[, 2])
      
      P_PCA <- plot_pair_ordination(PCA_DATA, "PCA", paste(SPECIES, PATCH, GAP_NAME, "PCA"), CENTROID_DISTANCE, paste0("PC1 = ", round(VARIANCE[1], 1), "%; PC2 = ", round(VARIANCE[2], 1), "%"))
      
      ggplot2::ggsave(file.path(PLOT_DIR, paste0(SPECIES, "_", PATCH, "_", GAP_NAME, "_PCA.png")), P_PCA, width = 8, height = 7, dpi = 400, bg = "white")
      
      ALL_SCORES[[length(ALL_SCORES) + 1L]] <- PCA_DATA
      
      # Save statistical results
      ALL_SUMMARIES[[length(ALL_SUMMARIES) + 1L]] <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP_NAME, Group1 = PAIR[1], Group2 = PAIR[2], N1 = sum(META_SUB$Group == PAIR[1]), N2 = sum(META_SUB$Group == PAIR[2]), Aitchison_centroid_distance = CENTROID_DISTANCE, PERMANOVA_R2 = PERMA$R2[1], PERMANOVA_F = PERMA$F[1], PERMANOVA_p = PERMA$`Pr(>F)`[1], PERMDISP_F = PERMDISP_F, PERMDISP_p = PERMDISP_P, NMDS_stress = NMDS_STRESS, PCA_PC1_percent = VARIANCE[1], PCA_PC2_percent = VARIANCE[2])
    }
  }
  
  SCORE_TABLE <- data.table::rbindlist(ALL_SCORES, fill = TRUE)
  SUMMARY_TABLE <- data.table::rbindlist(ALL_SUMMARIES, fill = TRUE)
  
  # Save scores and statistics
  data.table::fwrite(SCORE_TABLE, file.path(OUTDIR, "03_statistics", paste0(PATCH, "_species_gap_PCA_NMDS_scores.csv")))
  data.table::fwrite(SUMMARY_TABLE, file.path(OUTDIR, "03_statistics", paste0(PATCH, "_species_gap_stats_summary.csv")))
  
  list(scores = SCORE_TABLE, summary = SUMMARY_TABLE)
}

# NOW , RUN DORSAL AND VENTRAL ANALYSES
ordination_d <- run_patch_species_ordinations(composition_dorsal, palette_dorsal, "DORSAL")
ordination_v <- if (nrow(composition_ventral)) run_patch_species_ordinations(composition_ventral, palette_ventral, "VENTRAL") else list(scores = data.table::data.table(), summary = data.table::data.table())


# 4. CREATE MASTER NMDS FIGURE FOR ALL 11 SPECIES
# Package: ggplot2
# Functions: facet_grid(), geom_point(), ggsave()

make_patch_ALL_SPECIESNMDS <- function(ORDINATION, PATCH) {
  
  SCORES <- ORDINATION$scores[Method == "NMDS"]
  if (!nrow(SCORES)) return(invisible(NULL))
  
  SCORES[, Species := factor(Species, levels = species_list)]
  SCORES[, Gap := factor(Gap, levels = c("Palaghat", "Goa"))]
  SCORES[, Group := factor(Group, levels = GROUP_ORDER)]
  
  P <- ggplot2::ggplot(SCORES, ggplot2::aes(Axis1, Axis2, colour = Group)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.8) +
    ggplot2::scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
    ggplot2::facet_grid(Species ~ Gap, scales = "free") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(strip.text.y = ggplot2::element_text(angle = 0, face = "bold"), legend.position = "bottom", panel.spacing = grid::unit(0.35, "lines")) +
    ggplot2::labs(title = paste("Master NMDS -", PATCH), subtitle = "Each species × gap panel is an independent ordination; axes are not shared.", x = "NMDS1", y = "NMDS2", colour = "Population")
  
  ggplot2::ggsave(file.path(OUTDIR, "05_plots/ALL_SPECIESNMDS", paste0("ALL_SPECIESNMDS_", PATCH, ".png")), P, width = 14, height = max(12, 1.2 * length(species_list)), dpi = 400, bg = "white")
  ggplot2::ggsave(file.path(OUTDIR, "05_plots/ALL_SPECIESNMDS", paste0("ALL_SPECIESNMDS_", PATCH, ".pdf")), P, width = 14, height = max(12, 1.2 * length(species_list)), bg = "white")
}

make_patch_ALL_SPECIESNMDS(ordination_d, "DORSAL")
make_patch_ALL_SPECIESNMDS(ordination_v, "VENTRAL")

# THIS PART IS VERY IMPORTANT. I HAVE ANALYSED THE PLUMAGE ON TWO PATHCES, DORSAL AND VENTRAL. SO I WOULD HAVE TO COMBINE THE AITCHISONS DISTANCE WITH EQUAL WEIGHTAGES
# SO ROOT OF [((0.5DORSAL)2 + (0.5VENTRAL)2)]

#  COMBINE DORSAL AND VENTRAL POPULATION CENTROIDS
# Package: base R
# intersect() - identify populations present in both patches
if (!is.null(population_v)) {
  
  KEY_D <- population_d$metadata$Population_Key
  KEY_V <- population_v$metadata$Population_Key
  COMMON_KEYS <- intersect(KEY_D, KEY_V)
  
  # Match the same species, gap and population in both patches
  IDX_D <- match(COMMON_KEYS, KEY_D)
  IDX_V <- match(COMMON_KEYS, KEY_V)
  
  COMMON_META <- data.table::copy(population_d$metadata[IDX_D])
  COMMON_META[, Dorsal_N_photos := population_d$metadata$N_photos[IDX_D]]
  COMMON_META[, Ventral_N_photos := population_v$metadata$N_photos[IDX_V]]
  
  # Combine CLR coordinates with equal 50:50 dorsal and ventral weighting
  COMBINED_CLR <- cbind(sqrt(0.5) * population_d$clr[IDX_D, , drop = FALSE], sqrt(0.5) * population_v$clr[IDX_V, , drop = FALSE])
  colnames(COMBINED_CLR) <- c(paste0("D_", colnames(population_d$clr)), paste0("V_", colnames(population_v$clr)))
  rownames(COMBINED_CLR) <- COMMON_KEYS
  
# CALCULATE COMBINED AITCHISON DISTANCES AND CONTRIBUTIONS
# Package: robCompositions
# aDist() - Aitchison distance for dorsal and ventral separately
# Package: data.table
# rbindlist() - combine resul
  
  DISTANCE_ROWS <- list()
  CONTRIBUTION_ROWS <- list()
  
  for (SPECIES in unique(COMMON_META$Species)) {
    for (GAP_NAME in names(DISTANCE_PAIRS)) {
      
      PAIR <- DISTANCE_PAIRS[[GAP_NAME]]
      KEY1 <- paste(SPECIES, GAP_NAME, PAIR[1], sep = "__")
      KEY2 <- paste(SPECIES, GAP_NAME, PAIR[2], sep = "__")
      
      # Find both populations in both plumage patches
      D1 <- match(KEY1, KEY_D)
      D2 <- match(KEY2, KEY_D)
      V1 <- match(KEY1, KEY_V)
      V2 <- match(KEY2, KEY_V)
      
      if (anyNA(c(D1, D2, V1, V2))) next
      
      # Calculate dorsal, ventral and combined distances
      D_DISTANCE <- as.numeric(res_d$distances[Species == SPECIES & Gap == GAP_NAME]$Aitchison_centroid_distance[1])
      V_DISTANCE <- as.numeric(res_v$distances[Species == SPECIES & Gap == GAP_NAME]$Aitchison_centroid_distance[1])
      COMBINED_DISTANCE <- sqrt((D_DISTANCE^2 + V_DISTANCE^2) / 2)
      
      # Calculate contributions of each dorsal and ventral colour component
      DELTA <- as.numeric(COMBINED_CLR[match(KEY1, rownames(COMBINED_CLR)), ] - COMBINED_CLR[match(KEY2, rownames(COMBINED_CLR)), ])
      NAMES <- colnames(COMBINED_CLR)
      SQUARED <- DELTA^2
      
      DISTANCE_ROWS[[length(DISTANCE_ROWS) + 1L]] <- data.table::data.table(Species = SPECIES, Patch = "COMBINED", Gap = GAP_NAME, Group1 = PAIR[1], Group2 = PAIR[2], Dorsal_Aitchison_distance = D_DISTANCE, Ventral_Aitchison_distance = V_DISTANCE, Combined_Aitchison_distance = COMBINED_DISTANCE)
      
      CONTRIBUTION_ROWS[[length(CONTRIBUTION_ROWS) + 1L]] <- data.table::data.table(Species = SPECIES, Gap = GAP_NAME, Comparison = paste(PAIR, collapse = " vs "), Component = NAMES, Delta_CLR_weighted = DELTA, Squared_Difference_weighted = SQUARED, Contribution_percent = if (sum(SQUARED) > 0) 100 * SQUARED / sum(SQUARED) else NA_real_)
    }
  }
  
  COMBINED_DISTANCES <- data.table::rbindlist(DISTANCE_ROWS, fill = TRUE)
  COMBINED_CONTRIBUTIONS <- data.table::rbindlist(CONTRIBUTION_ROWS, fill = TRUE)
  
  # Save combined distances and colour-class contributions
  data.table::fwrite(COMBINED_DISTANCES, file.path(OUTDIR, "03_statistics/COMBINED", "COMBINED_Aitchison_distances_by_species_and_gap.csv"))
  data.table::fwrite(COMBINED_CONTRIBUTIONS, file.path(OUTDIR, "04_class_interpretation", "COMBINED_Aitchison_component_contributions_by_species.csv"))
  
  

# 3. COMBINED NMDS FOR EACH GAP  AI USAGE FOR THE FOR LOOPS.. AND LOOPING EVERYTHING 
# Package: vegan
# vegdist() - Euclidean distance in combined weighted CLR space
# Package: ecodist
# nmds()- NMDS
# nmds.min() - minimum-stress configuration
  
  for (GAP_NAME in names(DISTANCE_PAIRS)) {
    
    IDX <- which(COMMON_META$Gap == GAP_NAME)
    GAP_META <- COMMON_META[IDX]
    PAIR <- DISTANCE_PAIRS[[GAP_NAME]]
    
    if (length(IDX) < 4L || !all(PAIR %in% GAP_META$Group)) next
    
    GAP_CLR <- COMBINED_CLR[IDX, , drop = FALSE]
    GAP_DISTANCE <- vegan::vegdist(GAP_CLR, method = "euclidean")
    
    set.seed(RANDOM_SEED)
    NMDS_FIT <- ecodist::nmds(GAP_DISTANCE, mindim = 2, maxdim = 2, nits = NMDS_RANDOM_STARTS, maxit = 500)
    NMDS_SCORES <- ecodist::nmds.min(NMDS_FIT, dims = 2)
    
    # Store ordination scores
    COMBINED_SCORES <- data.table::copy(GAP_META)
    COMBINED_SCORES[, `:=`(NMDS1 = NMDS_SCORES[, 1], NMDS2 = NMDS_SCORES[, 2])]
    COMBINED_SCORES[, Group := factor(Group, levels = GROUP_ORDER)]
    
    # Match north and south population points for each species
    LINKS <- merge(COMBINED_SCORES[Group == PAIR[1], .(Species, x = NMDS1, y = NMDS2)], COMBINED_SCORES[Group == PAIR[2], .(Species, xend = NMDS1, yend = NMDS2)], by = "Species")
    LINKS[, `:=`(xmid = (x + xend) / 2, ymid = (y + yend) / 2)]
    
    # Add full-space combined Aitchison distances to the links
    LINKS <- merge(LINKS, COMBINED_DISTANCES[Gap == GAP_NAME, .(Species, Distance = Combined_Aitchison_distance)], by = "Species", all.x = TRUE)
    
    # Plot combined dorsal-ventral NMDS
    P_COMBINED <- ggplot2::ggplot(COMBINED_SCORES, ggplot2::aes(NMDS1, NMDS2, colour = Group)) +
      ggplot2::geom_segment(data = LINKS, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = "grey35", linewidth = 0.45) +
      ggplot2::geom_point(size = 2.7, alpha = 0.85) +
      ggplot2::geom_text(ggplot2::aes(label = Species), size = 2.5, vjust = -0.8, show.legend = FALSE, check_overlap = TRUE) +
      ggplot2::geom_label(data = LINKS, ggplot2::aes(x = xmid, y = ymid, label = round(Distance, 2)), inherit.aes = FALSE, size = 2.5, fill = "white") +
      ggplot2::scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
      ggplot2::theme_classic(base_size = 13) +
      ggplot2::theme(legend.position = "bottom") +
      ggplot2::labs(title = paste("Combined dorsal-ventral NMDS -", GAP_NAME), subtitle = paste("50:50 dorsal-ventral weighting | Stress =", round(attr(NMDS_SCORES, "stress"), 4)), x = "NMDS1", y = "NMDS2", colour = "Population")
    
    # Save combined NMDS figures and coordinates
    ggplot2::ggsave(file.path(OUTDIR, "05_plots/ALL_SPECIESNMDS", paste0("ALL_SPECIESNMDS_COMBINED_", GAP_NAME, ".png")), P_COMBINED, width = 10, height = 7, dpi = 400, bg = "white")
    ggplot2::ggsave(file.path(OUTDIR, "05_plots/ALL_SPECIESNMDS", paste0("ALL_SPECIESNMDS_COMBINED_", GAP_NAME, ".pdf")), P_COMBINED, width = 10, height = 7, bg = "white")
    data.table::fwrite(COMBINED_SCORES, file.path(OUTDIR, "03_statistics/COMBINED", paste0("COMBINED_ALL_SPECIESNMDS_", GAP_NAME, "_scores.csv")))
  }
}


# finsihed chromatic analyses


# starting achromaic analyses using Michelsons contrast.
## this was developed after Dr Anand's comment of analysing the achromatic measures seperately. AI help was taken to find the papers that did similar things as the 
## methodological discourse was adready well setteled. We had setteled on using Relative contrast measure and standardising the photo using 
## blackest pixel in each photograph. 

# LITERATURE AND METHODOLOGICAL RATIONALE
# 1. Michelson, A.A. (1927). Studies in Optics.
#    Classical definition of Michelson contrast:
#    (Lmax - Lmin) / (Lmax + Lmin).

# 2. Lind, O., Karlsson, S. & Kelber, A. (2013).
#Brightness Discrimination in Budgerigars (Melopsittacus
#undulatus)
#Demonstrates the use of Michelson contrast in avian
#achromatic brightness discrimination.

# 3. van den Berg, C.P., Troscianko, J., Endler, J.A. et al.
# (2020). Quantitative Colour Pattern Analysis (QCPA):
# A comprehensive framework for the analysis of colour
# patterns in nature. Methods in Ecology and Evolution
# 11:316-332. DOI: 10.1111/2041-210X.13328
# QCPA integrates calibrated photography, visual modelling,
# spatial acuity, receptor-noise-limited contrast, adjacency,
# visual contrast and boundary strength analysis.
#
# 4. Endler, J.A. & Mielke, P.W. (2005).
# Comparing entire colour patterns as birds see them.
# Biological Journal of the Linnean Society 86:405-431.
# DOI: 10.1111/j.1095-8312.2005.00540.x
# Supports analysing spatial relationships across entire
# plumage patterns rather than isolated colour patches.
#
# 5. Vorobyev, M. & Osorio, D. (1998).
# Receptor noise as a determinant of colour thresholds.
# ceedings of the Royal Society B 265:351-358.
# DOI: 10.1098/rspb.1998.0302
# Theoretical foundation for receptor-noise-limited
#visual discrimination models.
#
# IMPORTANT METHODOLOGICAL DISTINCTION:
# This analysis is QCPA-informed, NOT a direct implementation
# of QCPA. I calculate physical image-based local luminance
# contrast rather than bird-specific receptor-noise-limited
# achromatic discrimination thresholds (Delta L).
#
# I use four neighbouring-pixel directions to quantify local
# plumage texture and luminance variation within the bird mask... 
# Both neighbouring pixels must belong to the bird region.
# Bird-background boundary contrast is therefore excluded.
#
# Pixel pairs are observations used to calculate each photo's
# contrast summaries. Statistical comparisons use photographs,
# NOT individual pixel pairs, as the replicate unit.


achromatic_analyses <- file.path(Rooot, "Acrhomatic_results_MCcontrast")

SAVE_PAIR_DATA <- TRUE
DIRECTIONS <- c("horizontal", "vertical", "diagonal_down_right", "diagonal_down_left")
PAIR_DEFINITIONS <- list(Palaghat = c("NPG", "SPG"), Goa = c("NGO", "SGO"))

dir.create(file.path(achromatic_analyses, "pixel_pairs"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(achromatic_analyses, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(achromatic_analyses, "statistics"), recursive = TRUE, showWarnings = FALSE)


#CONVERT sRGB TO LINEAR RGB
# Standard sRGB transfer function.
# The nonlinear sRGB values must be linearised before
# calculating physical relative luminance.

srgb_to_linear <- function(X) { X <- pmin(pmax(X, 0), 1); ifelse(X <= 0.04045, X / 12.92, ((X + 0.055) / 1.055)^2.4) }



# CALCULATE LINEAR RELATIVE LUMINANCE
# Standard sRGB-to-XYZ Y-channel coefficients.
# Red = 0.2126729, Green = 0.7151522, Blue = 0.0721750.
# This is image-derived relative luminance, NOT bird double-
# cone quantum catch or a receptor-noise model.


rgb_to_linear_luminance <- function(IMAGE) {
  R <- srgb_to_linear(IMAGE[, , 1])
  G <- srgb_to_linear(IMAGE[, , 2])
  B <- srgb_to_linear(IMAGE[, , 3])
  0.2126729 * R + 0.7151522 * G + 0.0721750 * B
}


# 4. EXTRACT NEIGHBOURING PIXEL PAIRS
# Four spatial directions:
# Horizontal, vertical and two diagonals.
# Only pairs where BOTH pixels belong to the bird mask remain.... AI Usage for looping using For and if statements.. 


get_direction_pairs <- function(Y, MASK, DIRECTION) {
  
  NR <- nrow(Y)
  NC <- ncol(Y)
  
  if (DIRECTION == "horizontal") {
    A <- Y[, seq_len(NC - 1L), drop = FALSE]
    B <- Y[, 2:NC, drop = FALSE]
    MA <- MASK[, seq_len(NC - 1L), drop = FALSE]
    MB <- MASK[, 2:NC, drop = FALSE]
  }
  
  if (DIRECTION == "vertical") {
    A <- Y[seq_len(NR - 1L), , drop = FALSE]
    B <- Y[2:NR, , drop = FALSE]
    MA <- MASK[seq_len(NR - 1L), , drop = FALSE]
    MB <- MASK[2:NR, , drop = FALSE]
  }
  
  if (DIRECTION == "diagonal_down_right") {
    A <- Y[seq_len(NR - 1L), seq_len(NC - 1L), drop = FALSE]
    B <- Y[2:NR, 2:NC, drop = FALSE]
    MA <- MASK[seq_len(NR - 1L), seq_len(NC - 1L), drop = FALSE]
    MB <- MASK[2:NR, 2:NC, drop = FALSE]
  }
  
  if (DIRECTION == "diagonal_down_left") {
    A <- Y[seq_len(NR - 1L), 2:NC, drop = FALSE]
    B <- Y[2:NR, seq_len(NC - 1L), drop = FALSE]
    MA <- MASK[seq_len(NR - 1L), 2:NC, drop = FALSE]
    MB <- MASK[2:NR, seq_len(NC - 1L), drop = FALSE]
  }
  
  KEEP <- MA & MB & is.finite(A) & is.finite(B)
  
  list(Y1 = A[KEEP], Y2 = B[KEEP])
}



# 5. CALCULATE STANDARD DEVIATION


safe_sd <- function(X) if (length(X) < 2L) NA_real_ else stats::sd(X, na.rm = TRUE)


#PROCESS ONE PHOTOGRAPH AND ONE PLUMAGE PATCH

# Michelson contrast:
# C = |Y1 - Y2| / (Y1 + Y2)
# Equivalent to (Ymax - Ymin) / (Ymax + Ymin).

# The absolute difference makes the result non-negative.
# Pairs with Y1 + Y2 = 0 are excluded because contrast is
# mathematically undefined when both pixels have zero luminance.


process_one_patch <- function(ROW, PATCH, MASK_FILE) {
  
  message("Processing ", ROW$Species, " / ", ROW$Photo_ID, " / ", PATCH)
  
  IMAGE <- read_rgb_image(ROW$Image_File)
  MASK <- read_mask_image(MASK_FILE) >= MASK_THRESHOLD
  stopifnot(identical(dim(MASK), dim(IMAGE$rgb)[1:2]))
  
  # Retain white bird pixels and remove transparent pixels
  MASK <- MASK & is.finite(IMAGE$alpha) & IMAGE$alpha > 0.5
  
  # Convert the complete RGB photograph to linear relative luminance
  Y <- rgb_to_linear_luminance(IMAGE$rgb)
  BIRD_Y <- Y[MASK]
  BIRD_Y <- BIRD_Y[is.finite(BIRD_Y)]
  
  SAMPLE_KEY <- paste(ROW$Species, ROW$Photo_ID, sep = "__")
  
  # Save optional compressed pixel-pair data
  PAIR_FILE <- file.path(achromatic_analyses, "pixel_pairs", paste0(gsub("[^A-Za-z0-9_-]", "_", SAMPLE_KEY), "_", PATCH, "_Michelson_pairs.csv.gz"))
  
  if (SAVE_PAIR_DATA) {
    PAIR_CON <- gzfile(PAIR_FILE, open = "wt")
    on.exit(close(PAIR_CON), add = TRUE)
    writeLines("Direction,Y1_linear,Y2_linear,Michelson_contrast", PAIR_CON)
  }
  
  DIRECTION_ROWS <- list()
  CONTRAST_LIST <- list()
  
  # Calculate local Michelson contrast in each direction
  for (DIRECTION in DIRECTIONS) {
    
    PAIRS <- get_direction_pairs(Y, MASK, DIRECTION)
    DENOM <- PAIRS$Y1 + PAIRS$Y2
    VALID <- is.finite(DENOM) & DENOM > 0
    
    CONTRAST <- abs(PAIRS$Y1[VALID] - PAIRS$Y2[VALID]) / DENOM[VALID]
    CONTRAST_LIST[[DIRECTION]] <- CONTRAST
    
    DIRECTION_ROWS[[DIRECTION]] <- data.table::data.table(Species = ROW$Species, Photo_ID = ROW$Photo_ID, Group = as.character(ROW$Group), Gap = ROW$Gap, Side = ROW$Side, Patch = PATCH, Direction = DIRECTION, n_within_patch_pairs = length(DENOM), n_zero_zero_pairs_excluded = sum(!VALID), n_valid_pairs = length(CONTRAST), mean_Michelson_contrast = if (length(CONTRAST)) mean(CONTRAST) else NA_real_, median_Michelson_contrast = if (length(CONTRAST)) median(CONTRAST) else NA_real_, sd_Michelson_contrast = safe_sd(CONTRAST))
    
    # Save individual pixel-pair values when requested
    if (SAVE_PAIR_DATA && length(CONTRAST)) {
      PAIR_CHUNK <- data.frame(Direction = DIRECTION, Y1_linear = PAIRS$Y1[VALID], Y2_linear = PAIRS$Y2[VALID], Michelson_contrast = CONTRAST)
      utils::write.table(PAIR_CHUNK, PAIR_CON, sep = ",", row.names = FALSE, col.names = FALSE, quote = FALSE)
    }
  }
  
  # Pool valid neighbouring pairs across all four directions.
  # Each pair contributes once; directions contribute according to their
  # number of available within-mask neighbouring pairs.
  ALL_CONTRAST <- unlist(CONTRAST_LIST, use.names = FALSE)
  
  PHOTO_SUMMARY <- data.table::data.table(Species = ROW$Species, Photo_ID = ROW$Photo_ID, Sample_ID = SAMPLE_KEY, Group = as.character(ROW$Group), Gap = ROW$Gap, Side = ROW$Side, Patch = PATCH, Image_File = ROW$Image_File, Mask_File = MASK_FILE, n_bird_pixels = length(BIRD_Y), n_valid_pixel_pairs = length(ALL_CONTRAST), n_zero_zero_pairs_excluded = sum(vapply(DIRECTION_ROWS, function(X) X$n_zero_zero_pairs_excluded, numeric(1))), Y_linear_min = min(BIRD_Y), Y_linear_max = max(BIRD_Y), mean_Michelson_contrast = mean(ALL_CONTRAST), median_Michelson_contrast = median(ALL_CONTRAST), sd_Michelson_contrast = safe_sd(ALL_CONTRAST), Pair_data_file = if (SAVE_PAIR_DATA) PAIR_FILE else NA_character_)
  
  list(summary = PHOTO_SUMMARY, directions = data.table::rbindlist(DIRECTION_ROWS))
}

# 7. PROCESS ALL SPECIES, PHOTOGRAPHS AND PLUMAGE PATCHES
# The existing MANIFEST supplies species, photograph, group,
# gap, side and mask paths.
#
# Each photograph is processed separately for DORSAL and VENTRAL.
# Missing masks are skipped; no values are imputed.!!!!  no false data generation in any aspects.. 


SUMMARY_ROWS <- list()
DIRECTION_ROWS <- list()

for (I in seq_len(nrow(MANIFEST))) {
  
  ROW <- MANIFEST[I]
  
  if (is.na(ROW$Group)) next
  
  MASKS <- c(DORSAL = ROW$Dorsal_Mask, VENTRAL = ROW$Ventral_Mask)
  
  for (PATCH in names(MASKS)) {
    
    MASK_FILE <- MASKS[[PATCH]]
    if (!file.exists(MASK_FILE)) next
    
    RESULT <- process_one_patch(ROW, PATCH, MASK_FILE)
    
    SUMMARY_ROWS[[length(SUMMARY_ROWS) + 1L]] <- RESULT$summary
    DIRECTION_ROWS[[length(DIRECTION_ROWS) + 1L]] <- RESULT$directions
  }
}

PHOTO_SUMMARY <- data.table::rbindlist(SUMMARY_ROWS)
DIRECTION_SUMMARY <- data.table::rbindlist(DIRECTION_ROWS)

# Keep populations in the specified order
PHOTO_SUMMARY[, Group := factor(Group, levels = GROUP_ORDER)]
DIRECTION_SUMMARY[, Group := factor(Group, levels = GROUP_ORDER)]

# Save photo-level and direction-level results
data.table::fwrite(PHOTO_SUMMARY, file.path(achromatic_analyses, "photo_patch_Michelson_summary.csv"))
data.table::fwrite(DIRECTION_SUMMARY, file.path(achromatic_analyses, "direction_level_Michelson_summary.csv"))


# POPULATION-LEVEL summaries... 
# Each photograph contributes one mean contrast value.
# Pixel pairs are NOT treated as independent biological replicates.

GROUP_DESC <- PHOTO_SUMMARY[, .(n_photos = .N, mean_of_photo_means = mean(mean_Michelson_contrast), median_of_photo_medians = median(median_Michelson_contrast), sd_of_photo_means = if (.N > 1L) stats::sd(mean_Michelson_contrast) else NA_real_, IQR_of_photo_means = stats::IQR(mean_Michelson_contrast)), by = .(Species, Patch, Gap, Group)]

data.table::fwrite(GROUP_DESC, file.path(achromatic_analyses, "group_level_descriptives_by_species.csv"))



# 9. NORTH-SOUTH WILCOXON TESTS
# Package: stats
# wilcox.test() - compares photograph-level mean contrast
# p.adjust()    - Benjamini-Hochberg correction... VERYY IMP, REDUCES P VALUES BY 2 TO 3 MAGNITUDES!!

# Separate tests are performed for each species, gap and patch.
# The BH correction is applied across species within each
# Patch x Gap family of tests.

TEST_ROWS <- list()

for (SPECIES in species_list) {
  for (PATCH in c("DORSAL", "VENTRAL")) {
    for (GAP in names(PAIR_DEFINITIONS)) {
      
      PAIR <- PAIR_DEFINITIONS[[GAP]]
      DATA <- PHOTO_SUMMARY[Species == SPECIES & Patch == PATCH & Gap == GAP]
      
      X <- DATA$mean_Michelson_contrast[as.character(DATA$Group) == PAIR[1]]
      Y <- DATA$mean_Michelson_contrast[as.character(DATA$Group) == PAIR[2]]
      
      X <- X[is.finite(X)]
      Y <- Y[is.finite(Y)]
      
      TEST <- if (length(X) >= 2L && length(Y) >= 2L) stats::wilcox.test(X, Y, exact = FALSE) else NULL
      
      TEST_ROWS[[length(TEST_ROWS) + 1L]] <- data.table::data.table(Species = SPECIES, Patch = PATCH, Gap = GAP, Group1 = PAIR[1], Group2 = PAIR[2], N1 = length(X), N2 = length(Y), Median1 = if (length(X)) median(X) else NA_real_, Median2 = if (length(Y)) median(Y) else NA_real_, P_value = if (is.null(TEST)) NA_real_ else TEST$p.value)
    }
  }
}

WILCOXON_RESULTS <- data.table::rbindlist(TEST_ROWS)
WILCOXON_RESULTS[, P_BH_within_patch_gap := stats::p.adjust(P_value, method = "BH"), by = .(Patch, Gap)]

data.table::fwrite(WILCOXON_RESULTS, file.path(achromatic_analyses, "north_south_Wilcoxon_by_species.csv"))



# 10. PLOT NORTH-SOUTH ACHROMATIC CONTRAST
# Package: ggplot2
# geom_boxplot()- population-level distributions
# geom_jitter() - individual photograph values
# facet_wrap()- separate species panels
#
# Each point is one photograph-level mean, not one pixel pair.


for (PATCH in c("DORSAL", "VENTRAL")) {
  for (GAP in names(PAIR_DEFINITIONS)) {
    
    PLOT_DATA <- PHOTO_SUMMARY[Patch == PATCH & Gap == GAP]
    if (!nrow(PLOT_DATA)) next
    
    P <- ggplot2::ggplot(PLOT_DATA, ggplot2::aes(x = Group, y = mean_Michelson_contrast, colour = Group)) +
      ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.2) +
      ggplot2::geom_jitter(width = 0.12, height = 0, size = 1.8, alpha = 0.7) +
      ggplot2::facet_wrap(~Species, scales = "free_y") +
      ggplot2::scale_colour_manual(values = GROUP_COLOURS, drop = FALSE) +
      ggplot2::theme_classic(base_size = 13) +
      ggplot2::theme(legend.position = "none", strip.text = ggplot2::element_text(face = "bold")) +
      ggplot2::labs(title = paste("Citizen-science", PATCH, "Michelson contrast:", GAP, "Gap"), subtitle = "Each point represents one photograph-level mean.", x = "Population", y = "Mean adjacent-pixel Michelson contrast")
    
    ggplot2::ggsave(file.path(achromatic_analyses, "plots", paste0("ALL_SPECIES_", PATCH, "_", GAP, "_Michelson.png")), P, width = 12, height = max(7, 2.6 * length(unique(PLOT_DATA$Species))), dpi = 300, bg = "white")
  }
}


# finished.


