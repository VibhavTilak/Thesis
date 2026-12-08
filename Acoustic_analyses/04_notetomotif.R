
library(dplyr)
library(tidyr)
library(stringr)


data <- read.csv(
  "file_path.csv",
  stringsAsFactors = FALSE,
  check.names = TRUE
)



print(colnames(data))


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




# Motif threshold = 0.26 seconds
motif_threshold <- 0.26


data <- data %>%

  arrange(
    Begin.File,
    Begin.Time..s.
  ) %>%

  
  group_by(
    Begin.File
  ) %>%

  mutate(


    Internote =
      Begin.Time..s. -
      lag(End.Time..s.),



    `Motif Number` =
      cumsum(
        row_number() == 1 |
        Internote > motif_threshold
      )

  ) %>%

  ungroup()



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


song_level_data <- data %>%

  group_by(
    Begin.File,
    Begin.Path,
    Region,
    `Motif Number`
  ) %>%

  summarise(

 

    LABEL = paste(
      unique(LABEL),
      collapse = ","
    ),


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


    Mean_Note_Delta_Freq =
      mean(
        Delta.Freq..Hz.,
        na.rm = TRUE
      ),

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



print(song_level_data)

output_dir <- "output"

if (!dir.exists(output_dir)) {

  dir.create(
    output_dir,
    recursive = TRUE
  )

}

write.csv(
  song_level_data,
  file.path(
    output_dir,
    "BCFU_motif_csv.csv"
  ),
  row.names = FALSE
)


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

cat (complete)
