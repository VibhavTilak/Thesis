# Libraries
library(dplyr)
library(ggplot2)
library(maps)
library(plotly)
library(htmlwidgets)

# =========================================
# READ DATA
# =========================================

df <- read.csv(
  "Genomic data - Sheet16.csv",
  stringsAsFactors = FALSE
)

# Clean column names
colnames(df) <- trimws(colnames(df))

# =========================================
# FILTER SPECIES WITH >4 SAMPLES
# =========================================

df_filtered <- df %>%
  group_by(species_name) %>%
  filter(n() > 4) %>%
  ungroup()

# =========================================
# EXTRACT LATITUDE / LONGITUDE
# =========================================

df_filtered$lat <- as.numeric(
  trimws(sub(",.*", "", df_filtered$LatLon))
)

df_filtered$lon <- as.numeric(
  trimws(sub(".*,", "", df_filtered$LatLon))
)

# =========================================
# BARRIER LATITUDES
# =========================================

palghat_gap <- 10.8
goa_gap     <- 15.5

# =========================================
# 150 km BUFFER
# 1 degree latitude ≈ 111 km
# =========================================

buffer_deg <- 150 / 111

# Palghat limits
palghat_upper <- palghat_gap + buffer_deg
palghat_lower <- palghat_gap - buffer_deg

# Goa limits
goa_upper <- goa_gap + buffer_deg
goa_lower <- goa_gap - buffer_deg

# =========================================
# SPECIES LIST
# =========================================

species_list <- unique(df_filtered$species_name)

# =========================================
# EMPTY SUMMARY TABLE
# =========================================

summary_table <- data.frame(
  Species_name = character(),
  Barrier_location = character(),
  Number_of_samples = integer(),
  Ring_numbers = character(),
  stringsAsFactors = FALSE
)

# =========================================
# BUILD SUMMARY TABLE FIRST
# =========================================

for (sp in species_list) {

  df_sp <- df_filtered %>%
    filter(species_name == sp)

  # -------------------------------------
  # COUNTS
  # -------------------------------------

  # PALGHAT
  palghat_above_zone <- sum(
    df_sp$lat > palghat_gap &
      df_sp$lat <= palghat_upper,
    na.rm = TRUE
  )

  palghat_below_zone <- sum(
    df_sp$lat < palghat_gap &
      df_sp$lat >= palghat_lower,
    na.rm = TRUE
  )

  # GOA
  goa_above_zone <- sum(
    df_sp$lat > goa_gap &
      df_sp$lat <= goa_upper,
    na.rm = TRUE
  )

  goa_below_zone <- sum(
    df_sp$lat < goa_gap &
      df_sp$lat >= goa_lower,
    na.rm = TRUE
  )

  # -------------------------------------
  # RING NUMBERS
  # -------------------------------------

  # PALGHAT
  palghat_above_rings <- df_sp$ring_num[
    df_sp$lat > palghat_gap &
      df_sp$lat <= palghat_upper
  ]

  palghat_below_rings <- df_sp$ring_num[
    df_sp$lat < palghat_gap &
      df_sp$lat >= palghat_lower
  ]

  # GOA
  goa_above_rings <- df_sp$ring_num[
    df_sp$lat > goa_gap &
      df_sp$lat <= goa_upper
  ]

  goa_below_rings <- df_sp$ring_num[
    df_sp$lat < goa_gap &
      df_sp$lat >= goa_lower
  ]

  # -------------------------------------
  # APPEND TO TABLE
  # -------------------------------------

  summary_table <- rbind(

    summary_table,

    data.frame(
      Species_name = sp,
      Barrier_location = "Above Palghat",
      Number_of_samples = palghat_above_zone,
      Ring_numbers = paste(
        palghat_above_rings,
        collapse = ", "
      ),
      stringsAsFactors = FALSE
    ),

    data.frame(
      Species_name = sp,
      Barrier_location = "Below Palghat",
      Number_of_samples = palghat_below_zone,
      Ring_numbers = paste(
        palghat_below_rings,
        collapse = ", "
      ),
      stringsAsFactors = FALSE
    ),

    data.frame(
      Species_name = sp,
      Barrier_location = "Above Goa",
      Number_of_samples = goa_above_zone,
      Ring_numbers = paste(
        goa_above_rings,
        collapse = ", "
      ),
      stringsAsFactors = FALSE
    ),

    data.frame(
      Species_name = sp,
      Barrier_location = "Below Goa",
      Number_of_samples = goa_below_zone,
      Ring_numbers = paste(
        goa_below_rings,
        collapse = ", "
      ),
      stringsAsFactors = FALSE
    )
  )
}

# =========================================
# SAVE SUMMARY TABLE FIRST
# =========================================

write.csv(
  summary_table,
  "Barrier_zone_summary.csv",
  row.names = FALSE
)

print(summary_table)

# =========================================
# INDIA MAP
# =========================================

india_map <- map_data("world", region = "India")

# =========================================
# NOW CREATE INTERACTIVE PLOTS
# =========================================

for (sp in species_list) {

  df_sp <- df_filtered %>%
    filter(species_name == sp)

  # -------------------------------------
  # GET SPECIES-SPECIFIC SUMMARY
  # -------------------------------------

  sp_summary <- summary_table %>%
    filter(Species_name == sp)

  summary_text <- paste0(

    "<b>",
    sp,
    "</b><br><br>",

    paste0(
      sp_summary$Barrier_location,
      ": ",
      sp_summary$Number_of_samples,
      "<br>Ring nums: ",
      sp_summary$Ring_numbers,
      collapse = "<br><br>"
    )
  )

  # =====================================
  # PLOT
  # =====================================

  p <- ggplot() +

    # India map
    geom_polygon(
      data = india_map,
      aes(x = long, y = lat, group = group),
      fill = "gray95",
      color = "black"
    ) +

    # PALGHAT ZONE
    annotate(
      "rect",
      xmin = 68,
      xmax = 98,
      ymin = palghat_lower,
      ymax = palghat_upper,
      alpha = 0.12,
      fill = "blue"
    ) +

    # GOA ZONE
    annotate(
      "rect",
      xmin = 68,
      xmax = 98,
      ymin = goa_lower,
      ymax = goa_upper,
      alpha = 0.12,
      fill = "red"
    ) +

    # POINTS
    geom_point(
      data = df_sp,
      aes(
        x = lon,
        y = lat,
        text = paste(
          "Ring:", ring_num,
          "<br>Species:", species_name,
          "<br>Lat:", round(lat, 3),
          "<br>Lon:", round(lon, 3)
        )
      ),
      color = "black",
      size = 0.5
    ) +

    # BARRIER LINES
    geom_hline(
      yintercept = palghat_gap,
      linetype = "dotted",
      color = "blue",
      linewidth = 1
    ) +

    geom_hline(
      yintercept = goa_gap,
      linetype = "dotted",
      color = "red",
      linewidth = 1
    ) +

    coord_fixed(1.3) +

    theme_minimal() +

    labs(
      title = paste("Species:", sp),
      x = "Longitude",
      y = "Latitude"
    )

  # =====================================
  # INTERACTIVE PLOT
  # =====================================

  interactive_plot <- ggplotly(
    p,
    tooltip = "text"
  )

  # =====================================
  # FLOATING SUMMARY BOX
  # =====================================

  interactive_plot <- interactive_plot %>%
    layout(
      annotations = list(
        list(
          x = 0.02,
          y = 0.98,
          xref = "paper",
          yref = "paper",
          align = "left",
          showarrow = FALSE,
          text = summary_text,
          bgcolor = "white",
          bordercolor = "black",
          borderwidth = 1,
          font = list(size = 10)
        )
      )
    )

  # =====================================
  # SAVE HTML
  # =====================================

  htmlwidgets::saveWidget(
    interactive_plot,
    file = paste0(
      "interactive_map_",
      gsub(" ", "_", sp),
      ".html"
    ),
    selfcontained = TRUE
  )
}
