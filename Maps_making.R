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
  "Genomic data - Sheet20.csv",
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
# INDIA MAP
# =========================================

india_map <- map_data("world", region = "India")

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
# LOOP THROUGH SPECIES
# =========================================

for (sp in species_list) {
  
  df_sp <- df_filtered %>%
    filter(species_name == sp)
  
  # =====================================
  # COUNTS WITHIN 150 km ZONES
  # =====================================
  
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
  
  # =====================================
  # RING NUMBERS IN EACH ZONE
  # =====================================
  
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
  
  # =====================================
  # SUMMARY BOX TEXT
  # =====================================
  
  summary_text <- paste0(
    
    "<b>PALGHAT GAP (±100 km)</b>",
    
    "<br><br>Above: ",
    palghat_above_zone,
    
    "<br>Ring nums: ",
    paste(palghat_above_rings, collapse = ", "),
    
    "<br><br>Below: ",
    palghat_below_zone,
    
    "<br>Ring nums: ",
    paste(palghat_below_rings, collapse = ", "),
    
    "<br><br><b>GOA GAP (±100 km)</b>",
    
    "<br><br>Above: ",
    goa_above_zone,
    
    "<br>Ring nums: ",
    paste(goa_above_rings, collapse = ", "),
    
    "<br><br>Below: ",
    goa_below_zone,
    
    "<br>Ring nums: ",
    paste(goa_below_rings, collapse = ", ")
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
    
    # -----------------------------------
  # PALGHAT 150 km ZONE
  # -----------------------------------
  annotate(
    "rect",
    xmin = 68,
    xmax = 98,
    ymin = palghat_lower,
    ymax = palghat_upper,
    alpha = 0.12,
    fill = "blue"
  ) +
    
    # -----------------------------------
  # GOA 150 km ZONE
  # -----------------------------------
  annotate(
    "rect",
    xmin = 68,
    xmax = 98,
    ymin = goa_lower,
    ymax = goa_upper,
    alpha = 0.12,
    fill = "red"
  ) +
    
    # -----------------------------------
  # SAMPLE POINTS
  # -----------------------------------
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
    
    # -----------------------------------
  # BARRIER LINES
  # -----------------------------------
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
  # ADD FLOATING SUMMARY BOX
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
  # SAVE INTERACTIVE HTML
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

