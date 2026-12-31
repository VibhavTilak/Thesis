# Libraries
library(dplyr)
library(ggplot2)
library(maps)
library(plotly)
library(htmlwidgets)

# Read data
df <- read.csv("Vibhav_thesis_acoustics - Sheet129.csv", stringsAsFactors = FALSE, check.names = FALSE)
colnames(df) <- trimws(colnames(df))

# Extract coordinates
df$Latitude <- as.numeric(trimws(df$Latitude))
df$Longitude <- as.numeric(trimws(df$Longitude))

df_filtered <- df %>%
  filter(!is.na(Latitude), !is.na(Longitude), !is.na(`ML Catalog Number`))

# Barrier locations
palghat_gap <- 10.8
goa_gap <- 15.5

# 200 km buffer on either side
buffer_deg <- 150 / 111

# Barrier limits
palghat_upper <- palghat_gap + buffer_deg
palghat_lower <- palghat_gap - buffer_deg

goa_upper <- goa_gap + buffer_deg
goa_lower <- goa_gap - buffer_deg

# PALGHAT ZONES
palghat_above <- df_filtered %>% filter(Latitude > palghat_gap, Latitude <= palghat_upper)
palghat_below <- df_filtered %>% filter(Latitude < palghat_gap, Latitude >= palghat_lower)

# GOA ZONES
goa_above <- df_filtered %>% filter(Latitude > goa_gap, Latitude <= goa_upper)
goa_below <- df_filtered %>% filter(Latitude < goa_gap, Latitude >= goa_lower)

# Summary table
summary_table <- bind_rows(
  data.frame(Barrier_location = "Above Palghat", Number_of_samples = nrow(palghat_above), ML_Catalog_Numbers = paste(palghat_above$`ML Catalog Number`, collapse = ", ")),
  data.frame(Barrier_location = "Below Palghat", Number_of_samples = nrow(palghat_below), ML_Catalog_Numbers = paste(palghat_below$`ML Catalog Number`, collapse = ", ")),
  data.frame(Barrier_location = "Above Goa", Number_of_samples = nrow(goa_above), ML_Catalog_Numbers = paste(goa_above$`ML Catalog Number`, collapse = ", ")),
  data.frame(Barrier_location = "Below Goa", Number_of_samples = nrow(goa_below), ML_Catalog_Numbers = paste(goa_below$`ML Catalog Number`, collapse = ", "))
)

print(summary_table)

# Export summary
write.csv(summary_table, "Barrier_zone_summary_200km.csv", row.names = FALSE)

# India map
india_map <- map_data("world", region = "India")

p <- ggplot() +
  
  # India map
  geom_polygon(data = india_map, aes(x = long, y = lat, group = group), fill = "gray95", color = "black") +
  
  # PALGHAT ZONE
  annotate("rect", xmin = 68, xmax = 98, ymin = palghat_lower, ymax = palghat_upper, alpha = 0.12, fill = "blue") +
  
  # GOA ZONE
  annotate("rect", xmin = 68, xmax = 98, ymin = goa_lower, ymax = goa_upper, alpha = 0.12, fill = "red") +
  
  # Specimen locations and ML catalogue numbers
  geom_point(data = df_filtered, aes(x = Longitude, y = Latitude, text = paste0("ML Catalog Number: ", `ML Catalog Number`, "<br>Latitude: ", round(Latitude, 3), "<br>Longitude: ", round(Longitude, 3))), color = "black", size = 1.5) +
  
  # Display ML catalogue numbers beside points
  geom_text(data = df_filtered, aes(x = Longitude, y = Latitude, label = `ML Catalog Number`), size = 2, nudge_y = 0.12, check_overlap = TRUE) +
  
  # BARRIER LINES
  geom_hline(yintercept = palghat_gap, linetype = "dotted", color = "blue", linewidth = 1) +
  geom_hline(yintercept = goa_gap, linetype = "dotted", color = "red", linewidth = 1) +
  
  coord_fixed(1.3) +
  theme_minimal() +
  labs(title = "Specimen Distribution Across Goa and Palghat Gaps", x = "Longitude", y = "Latitude")

# Interactive map
interactive_plot <- ggplotly(p, tooltip = "text")

# Save interactive map
htmlwidgets::saveWidget(interactive_plot, "interactive_specimen_map_200km.html", selfcontained = TRUE)

message("Complete!")
