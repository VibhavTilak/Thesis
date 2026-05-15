# Libraries
library(dplyr)
library(ggplot2)
library(maps)
library(plotly)
library(htmlwidgets)

# =========================================
# READ DATA
# =========================================

df_filter <- read.csv(
  "Vibhav_thesis_acoustics - BCFU_MLcat.csv",
  stringsAsFactors = FALSE
)

#filter and clean
df = data.frame(df_filter$ML.Catalog.Number, df_filter$Latitude, df_filter$Longitude)
colnames(df) <- c("ML.Catalog.Number", "Latitude", "Longitude" )
colnames(df) <- trimws(colnames(df))
head(df)

# =========================================
# EXTRACT LATITUDE / LONGITUDE
# =========================================

df$Latitude <- as.numeric(
  trimws(sub(",.*", "", df$Latitude))
)

df$Longitude <- as.numeric(
  trimws(sub(".*,", "", df$Longitude))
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
# COUNTS WITHIN 150 km ZONES
# =========================================

# PALGHAT
palghat_above_zone <- sum(
  df$Latitude > palghat_gap &
    df$Latitude <= palghat_upper,
  na.rm = TRUE
)

palghat_below_zone <- sum(
  df$Latitude < palghat_gap &
    df$Latitude >= palghat_lower,
  na.rm = TRUE
)

# GOA
goa_above_zone <- sum(
  df$Latitude > goa_gap &
    df$Latitude <= goa_upper,
  na.rm = TRUE
)

goa_below_zone <- sum(
  df$Latitude < goa_gap &
    df$Latitude >= goa_lower,
  na.rm = TRUE
)

# =========================================
# ML CATALOGUE NUMBERS
# =========================================

# PALGHAT
palghat_above_catalogues <- df$ML.Catalog.Number[
  df$Latitude > palghat_gap &
    df$Latitude <= palghat_upper
]

palghat_below_catalogues <- df$ML.Catalog.Number[
  df$Latitude < palghat_gap &
    df$Latitude >= palghat_lower
]

# GOA
goa_above_catalogues <- df$ML.Catalog.Number[
  df$Latitude > goa_gap &
    df$Latitude <= goa_upper
]

goa_below_catalogues <- df$ML.Catalog.Number[
  df$Latitude < goa_gap &
    df$Latitude >= goa_lower
]

# =========================================
# SUMMARY TABLE
# =========================================

summary_table <- data.frame(
  
  Barrier_location = c(
    "Above Palghat",
    "Below Palghat",
    "Above Goa",
    "Below Goa"
  ),
  
  Number_of_samples = c(
    palghat_above_zone,
    palghat_below_zone,
    goa_above_zone,
    goa_below_zone
  ),
  
  MLcatalogue_numbers = c(
    paste(palghat_above_catalogues,
          collapse = ", "),
    
    paste(palghat_below_catalogues,
          collapse = ", "),
    
    paste(goa_above_catalogues,
          collapse = ", "),
    
    paste(goa_below_catalogues,
          collapse = ", ")
  ),
  
  stringsAsFactors = FALSE
)

# =========================================
# SAVE SUMMARY TABLE
# =========================================

write.csv(
  summary_table,
  "MLcatalogue_barrier_summary.csv",
  row.names = FALSE
)

print(summary_table)

# =========================================
# SUMMARY BOX TEXT
# =========================================

summary_text <- paste0(
  
  "<b>PALGHAT GAP (±100 km)</b>",
  
  "<br><br>Above: ",
  palghat_above_zone,
  
  "<br>ML Catalogues: ",
  paste(palghat_above_catalogues,
        collapse = ", "),
  
  "<br><br>Below: ",
  palghat_below_zone,
  
  "<br>ML Catalogues: ",
  paste(palghat_below_catalogues,
        collapse = ", "),
  
  "<br><br><b>GOA GAP (±100 km)</b>",
  
  "<br><br>Above: ",
  goa_above_zone,
  
  "<br>ML Catalogues: ",
  paste(goa_above_catalogues,
        collapse = ", "),
  
  "<br><br>Below: ",
  goa_below_zone,
  
  "<br>ML Catalogues: ",
  paste(goa_below_catalogues,
        collapse = ", ")
)

# =========================================
# PLOT
# =========================================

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
  data = df,
  aes(
    x = Longitude,
    y = Latitude ,
    text = paste(
      "ML Catalogue:", ML.Catalog.Number,
      "<br>Lat:", round(Latitude , 4),
      "<br>Lon:", round(Longitude, 4)
    )
  ),
  color = "black",
  size = 1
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
    title = "BCFU - MLcatalogue loations",
    x = "Longitude",
    y = "Latitude"
  )

# =========================================
# INTERACTIVE PLOT
# =========================================

interactive_plot <- ggplotly(
  p,
  tooltip = "text"
)

# =========================================
# FLOATING SUMMARY BOX
# =========================================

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

# =========================================
# SAVE HTML
# =========================================

htmlwidgets::saveWidget(
  interactive_plot,
  "MLcatalogue_interactive_map.html",
  selfcontained = TRUE
)

# Show plot
interactive_plot
