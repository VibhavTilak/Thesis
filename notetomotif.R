# ============================================================
# LOAD LIBRARIES
# ============================================================

library(dplyr)
library(tidyr)
library(stringr)


# ============================================================
# READ DATA
# ============================================================

data <- read.csv(
  "file_path.csv",
  stringsAsFactors = FALSE,
  check.names = TRUE
)


# ============================================================
# CHECK COLUMN NAMES
# ============================================================

print(colnames(data))


# ============================================================
# STEP 1: CLEAN LABEL COLUMN
# ============================================================
# We only want:
#
# s = song
# c = call
#
# Anything extra after the label is removed.
# ============================================================

data <- data %>%
  mutate(
    LABEL = str_trim(LABEL),

    LABEL = str_to_lower(
      str_extract(
        LABEL,
        "^[sc]"
      )
    )
  )


# ============================================================
# STEP 2: SORT NOTES WITHIN EACH RECORDING
#          AND CALCULATE INTER-NOTE INTERVAL
# ============================================================

# Motif threshold = 0.26 seconds
motif_threshold <- 0.26


data <- data %>%

  # ----------------------------------------------------------
  # Sort notes chronologically within each recording
  # ----------------------------------------------------------

  arrange(
    Begin.File,
    Begin.Time..s.
  ) %>%

  # ----------------------------------------------------------
  # Treat each recording independently
  # ----------------------------------------------------------

  group_by(
    Begin.File
  ) %>%

  mutate(

    # --------------------------------------------------------
    # INTER-NOTE INTERVAL
    #
    # Current note BEGIN time
    # minus
    # previous note END time
    #
    # First note in each recording = NA
    # --------------------------------------------------------

    Internote =
      Begin.Time..s. -
      lag(End.Time..s.),


    # --------------------------------------------------------
    # MOTIF NUMBER
    #
    # First note = Motif 1
    #
    # Gap <= 0.26 s = SAME motif
    #
    # Gap > 0.26 s = NEW motif
    # --------------------------------------------------------

    `Motif Number` =
      cumsum(
        row_number() == 1 |
        Internote > motif_threshold
      )

  ) %>%

  ungroup()


# ============================================================
# STEP 3: CHECK MOTIF ASSIGNMENT
# ============================================================

print(
  data %>%
    select(
      Begin.File,
      Region,
      Begin.Time..s.,
      End.Time..s.,
      Internote,
      LABEL,
      `Motif Number`
    ) %>%
    head(30)
)


# ============================================================
# STEP 4: CONVERT NOTE LEVEL → MOTIF LEVEL
# ============================================================

song_level_data <- data %>%

  group_by(
    Begin.File,
    Begin.Path,
    Region,
    `Motif Number`
  ) %>%

  summarise(

    # --------------------------------------------------------
    # LABEL
    # --------------------------------------------------------
    #
    # Ideally all notes in a motif have the same label:
    # s or c
    #
    # If multiple labels occur, preserve them.
    # --------------------------------------------------------

    LABEL = paste(
      unique(LABEL),
      collapse = ","
    ),


    # --------------------------------------------------------
    # TIME VARIABLES
    # --------------------------------------------------------

    Song_Start =
      min(
        Begin.Time..s.,
        na.rm = TRUE
      ),

    Song_End =
      max(
        End.Time..s.,
        na.rm = TRUE
      ),

    Song_Duration =
      Song_End - Song_Start,


    # --------------------------------------------------------
    # STRUCTURE
    # --------------------------------------------------------

    Notes_per_Song =
      n(),

    Mean_Note_Duration =
      mean(
        Delta.Time..s.,
        na.rm = TRUE
      ),

    Mean_Internote_Duration =
      mean(
        Internote,
        na.rm = TRUE
      ),

    Longest_Note =
      max(
        Delta.Time..s.,
        na.rm = TRUE
      ),

    Longest_Pause =
      max(
        Internote,
        na.rm = TRUE
      ),

    Shortest_Note =
      min(
        Delta.Time..s.,
        na.rm = TRUE
      ),

    Shortest_Pause =
      min(
        Internote,
        na.rm = TRUE
      ),


    # --------------------------------------------------------
    # FREQUENCY STRUCTURE
    # --------------------------------------------------------

    Min_Low_Freq =
      min(
        Low.Freq..Hz.,
        na.rm = TRUE
      ),

    Max_High_Freq =
      max(
        High.Freq..Hz.,
        na.rm = TRUE
      ),


    # --------------------------------------------------------
    # FREQUENCY CHANGE
    # --------------------------------------------------------

    Mean_Note_Delta_Freq =
      mean(
        Delta.Freq..Hz.,
        na.rm = TRUE
      ),


    # --------------------------------------------------------
    # SPECTRAL FEATURES
    # --------------------------------------------------------

    Mean_Note_Peak_Freq =
      mean(
        Peak.Freq..Hz.,
        na.rm = TRUE
      ),

    Min_Peak_Freq =
      min(
        Peak.Freq..Hz.,
        na.rm = TRUE
      ),

    Max_Peak_Freq =
      max(
        Peak.Freq..Hz.,
        na.rm = TRUE
      ),

    Mean_Note_Center_Freq =
      mean(
        Center.Freq..Hz.,
        na.rm = TRUE
      ),

    Mean_Note_BW90 =
      mean(
        BW.90...Hz.,
        na.rm = TRUE
      ),

    Mean_Note_Freq5 =
      mean(
        Freq.5...Hz.,
        na.rm = TRUE
      ),

    Mean_Note_Freq95 =
      mean(
        Freq.95...Hz.,
        na.rm = TRUE
      ),

    Mean_Note_Freq25 =
      mean(
        Freq.25...Hz.,
        na.rm = TRUE
      ),

    Mean_Note_Freq75 =
      mean(
        Freq.75...Hz.,
        na.rm = TRUE
      ),

    .groups = "drop"
  )


# ============================================================
# STEP 5: CREATE MOTIF LABELS
# ============================================================
#
# NPG:
#   S1, S2, S3...
#   C1, C2, C3...
#
# SPG:
#   S1, S2, S3...
#   C1, C2, C3...
#
# Numbering restarts independently for each REGION
# and each RECORDING.
# ============================================================

song_level_data <- song_level_data %>%

  arrange(
    Region,
    Begin.File,
    Song_Start
  ) %>%

  group_by(
    Region,
    Begin.File,
    LABEL
  ) %>%

  mutate(

    `Motif Label Number` =
      row_number(),

    `Motif Label` =
      paste0(
        toupper(LABEL),
        `Motif Label Number`
      )

  ) %>%

  ungroup()


# ============================================================
# STEP 6: ADD DERIVED VARIABLES
# ============================================================

song_level_data <- song_level_data %>%

  mutate(

    # Overall motif bandwidth
    Song_Bandwidth =
      Max_High_Freq -
      Min_Low_Freq,

    # Notes per second
    Note_Rate =
      Notes_per_Song /
      Song_Duration

  )


# ============================================================
# STEP 7: REORDER COLUMNS
# ============================================================

song_level_data <- song_level_data %>%

  select(

    # Identification
    Begin.File,
    Begin.Path,
    Region,

    # Motif identification
    `Motif Number`,
    LABEL,
    `Motif Label Number`,
    `Motif Label`,

    # Time
    Song_Start,
    Song_End,
    Song_Duration,

    # Structure
    Notes_per_Song,
    Mean_Note_Duration,
    Mean_Internote_Duration,
    Longest_Note,
    Longest_Pause,
    Shortest_Note,
    Shortest_Pause,

    # Frequency
    Min_Low_Freq,
    Max_High_Freq,
    Song_Bandwidth,
    Mean_Note_Delta_Freq,

    # Spectral features
    Mean_Note_Peak_Freq,
    Min_Peak_Freq,
    Max_Peak_Freq,
    Mean_Note_Center_Freq,
    Mean_Note_BW90,
    Mean_Note_Freq5,
    Mean_Note_Freq95,
    Mean_Note_Freq25,
    Mean_Note_Freq75,

    # Derived
    Note_Rate
  )


# ============================================================
# STEP 8: CHECK RESULT
# ============================================================

print(song_level_data)


# ============================================================
# STEP 9: CREATE OUTPUT DIRECTORY
# ============================================================

output_dir <- "output"

if (!dir.exists(output_dir)) {

  dir.create(
    output_dir,
    recursive = TRUE
  )

}


# ============================================================
# STEP 10: SAVE CSV
# ============================================================

write.csv(
  song_level_data,
  file.path(
    output_dir,
    "BCFU_motif_csv.csv"
  ),
  row.names = FALSE
)


# ============================================================
# STEP 11: SAVE TAB-DELIMITED TXT
# ============================================================

write.table(
  song_level_data,
  file.path(
    output_dir,
    "BCFU_motif_txt.txt"
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# ============================================================
# STEP 12: SUMMARY
# ============================================================

cat("\n")
cat("============================================\n")
cat("MOTIF ANALYSIS COMPLETE\n")
cat("============================================\n")

cat(
  "Motif threshold: ",
  motif_threshold,
  " seconds\n",
  sep = ""
)

cat(
  "Number of recordings: ",
  n_distinct(song_level_data$Begin.File),
  "\n",
  sep = ""
)

cat(
  "Number of motifs: ",
  nrow(song_level_data),
  "\n",
  sep = ""
)

cat(
  "S motifs: ",
  sum(song_level_data$LABEL == "s"),
  "\n",
  sep = ""
)

cat(
  "C motifs: ",
  sum(song_level_data$LABEL == "c"),
  "\n",
  sep = ""
)

cat("\n")
cat("Motifs by Region:\n")
print(
  song_level_data %>%
    count(
      Region,
      LABEL,
      name = "Number_of_Motifs"
    )
)

cat("\n")
cat("============================================\n")
