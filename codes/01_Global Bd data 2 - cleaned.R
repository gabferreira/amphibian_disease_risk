setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect")

library(dplyr)
library(ggplot2)
library(maps)
library(rnaturalearth)
library(rnaturalearthdata)
library(sf)   
library(scatterpie)
library(tidyr)
library(countrycode)
library(FNN)  # for nearest neighbors
library(stringr)


# Read in data files
diagnostics <- read.csv("Diagnostics_output.csv")
events <- read.csv("Events_output.csv")
samples <- read.csv("Samples_output.csv")
tissues <- read.csv("Tissues_output.csv")

merged_data <- samples %>%
  left_join(diagnostics, by = "materialSampleID", relationship = "many-to-many") %>%
  left_join(tissues, by = "materialSampleID", relationship = "many-to-many") %>%
  left_join(events, by = "eventID", relationship = "many-to-many")

merged_data_clean <- merged_data %>%
  filter(!is.na(decimalLatitude), 
         !is.na(decimalLongitude), 
         !is.na(diseaseDetected))
nrow(merged_data_clean)
# [1] 76258

# Step 1: Clean the detection categories
merged_data_clean <- merged_data_clean %>%
  mutate(diseaseDetected_clean = case_when(
    tolower(diseaseDetected) == "true"  ~ "positive",
    tolower(diseaseDetected) == "false" ~ "negative",
    diseaseDetected %in% c("UNKNOWN", "NO_CONFIDENCE") ~ "unknown",
    TRUE ~ NA_character_
  ))
nrow(merged_data_clean)
# [1] 76258

country_summary <- merged_data_clean %>%
  filter(!is.na(diseaseDetected)) %>%
  mutate(diseaseDetected = tolower(diseaseDetected),
         diseaseDetected = case_when(
           diseaseDetected %in% c("true", "yes") ~ "positive",
           diseaseDetected %in% c("false", "no") ~ "negative",
           TRUE ~ "unknown"   # covers anything else like "UNKNOWN", "NO_CONFIDENCE"
         )) %>%
  group_by(country, diseaseDetected) %>%
  summarise(count = n(), .groups = "drop") %>%
  pivot_wider(names_from = diseaseDetected, values_from = count, values_fill = list(count = 0))

#Force in missing columns if they don't exist
if(!"positive" %in% colnames(country_summary)) country_summary$positive <- 0
if(!"negative" %in% colnames(country_summary)) country_summary$negative <- 0
if(!"unknown" %in% colnames(country_summary))  country_summary$unknown  <- 0

#get country codes into merged data
merged_data_clean$iso_a3 <- countrycode(merged_data_clean$country, origin = "country.name", destination = "iso3c")

# Step 2: Summarize positive/negative/unknown by country and iso_a3
country_summary <- merged_data_clean %>%
  group_by(country, iso_a3) %>%
  summarize(
    positive = sum(diseaseDetected_clean == "positive", na.rm = TRUE),
    negative = sum(diseaseDetected_clean == "negative", na.rm = TRUE),
    unknown  = sum(diseaseDetected_clean == "unknown",  na.rm = TRUE),
    .groups = 'drop'
  )

world_map <- ne_countries()
plot(world_map)
# Step 3: Recompute world map centroids (assuming your world_map object exists)
world_map_centroids <- world_map %>%
  st_point_on_surface() %>%    # better than st_centroid for non-polygon shapes
  st_coordinates() %>%
  as.data.frame() %>%
  bind_cols(world_map %>% st_drop_geometry() %>% select(name, iso_a3)) %>%
  rename(X = X, Y = Y, country = name)

# Step 4: Add missing French Guiana manually
world_map_centroids <- world_map_centroids %>%
  add_row(
    X = -53.1258,
    Y = 3.9339,
    country = "French Guiana",
    iso_a3 = "GUF"
  )

# Step 5: Join summaries to centroids
pie_data <- country_summary %>%
  left_join(world_map_centroids, by = "iso_a3") %>%
  mutate(total = positive + negative + unknown,
         radius = sqrt(total) / 10)  # scale size

# Step 6: Keep only places with at least 1 sample
pie_data_plot <- pie_data %>%
  filter(total > 0)

# Step 7: Plot
ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot,
    aes(x = X, y = Y, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(values = c(
    "positive" = "#E69F00",  # orange = Bd detected
    "negative" = "#56B4E9",  # blue = Bd not detected
    "unknown" = "grey70"
  )) +
  labs(fill = "Bd Detection")


#try a different radius

pie_data_plot <- pie_data_plot %>%
  mutate(radius = (total)^(1/3) / 2.3)  # softer scaling

ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot,
    aes(x = X, y = Y, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(values = c(
    "positive" = "#E69F00",  # orange = Bd detected
    "negative" = "#56B4E9",  # blue = Bd not detected
    "unknown" = "grey70"
  )) +
  labs(fill = "Bd Detection")

#try a dynamic radius that changes with the data

# Find the maximum sample size
max_total <- max(pie_data_plot$total, na.rm = TRUE)

# Then set the radius dynamically
pie_data_plot <- pie_data_plot %>%
  mutate(radius = (total)^(1/3) / (max_total)^(1/6))

pie_data_plot <- pie_data_plot %>%
  mutate(radius = (total)^(1/3) / (max_total)^(1/6) * 1.5)  # 1.5 makes all pies bigger

ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot,
    aes(x = X, y = Y, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(values = c(
    "positive" = "#E69F00",  # orange = Bd detected
    "negative" = "#56B4E9",  # blue = Bd not detected
    "unknown" = "grey70"
  )) +
  labs(fill = "Bd Detection")

#add jitter

set.seed(123)  # for reproducibility

pie_data_plot <- pie_data_plot %>%
  mutate(
    X_jitter = X + runif(n(), min = -1, max = 1),  # jitter longitude
    Y_jitter = Y + runif(n(), min = -1, max = 1)   # jitter latitude
  )

ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot,
    aes(x = X_jitter, y = Y_jitter, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(values = c(
    "positive" = "#E69F00",  # orange = Bd detected
    "negative" = "#56B4E9",  # blue = Bd not detected
    "unknown" = "grey70"
  )) +
  labs(fill = "Bd Detection")

#"intelligent" jittering

pie_data_plot_clean <- pie_data_plot %>%
  filter(!is.na(X) & !is.na(Y))

# Find nearest neighbor distances
nn <- get.knn(pie_data_plot_clean[, c("X", "Y")], k = 1)

set.seed(123)

pie_data_plot_clean <- pie_data_plot_clean %>%
  mutate(
    nn_dist = nn$nn.dist,
    X_jitter = ifelse(nn_dist < 2, X + runif(n(), -0.8, 0.8), X),
    Y_jitter = ifelse(nn_dist < 2, Y + runif(n(), -0.8, 0.8), Y)
  )


ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot_clean,
    aes(x = X_jitter, y = Y_jitter, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(values = c(
    "positive" = "#E69F00",  # orange = Bd detected
    "negative" = "#56B4E9",  # blue = Bd not detected
    "unknown" = "grey70"
  )) +
  labs(fill = "Bd Detection")


#add more jitter and add legend

set.seed(123)  # for reproducibility
pie_data_plot_clean <- pie_data_plot_clean %>%
  mutate(
    nn_dist = nn$nn.dist,
    X_jitter = ifelse(nn_dist < 2, X + runif(n(), -1.5, 1.5), X),   # more jitter
    Y_jitter = ifelse(nn_dist < 2, Y + runif(n(), -1.5, 1.5), Y)
  )

pie_data_plot_clean <- pie_data_plot_clean %>%
  mutate(radius = (total)^(1/3.5) / 2.5)  # softer scaling and slightly bigger

# 5. Plot
ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot_clean,
    aes(x = X_jitter, y = Y_jitter, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(
    name = "Bd Detection",   # <- Color legend title
    values = c(
      "positive" = "#E69F00",  # Bd detected = orange
      "negative" = "#56B4E9",  # Bd not detected = blue
      "unknown" = "grey70"     # Unknown detection
    ),
    labels = c(
      "positive" = "Bd Positive",
      "negative" = "Bd Negative",
      "unknown" = "Bd Unknown"
    )
  ) +
  labs(fill = "Bd Detection") +
  geom_scatterpie_legend(
    pie_data_plot_clean$radius,
    x = -170, y = -55,
    n = 4,
    labeller = function(r) round((r * 2.5)^4)  # correct label back to sample number
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

#try adjusting sample size legend

ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot_clean,
    aes(x = X_jitter, y = Y_jitter, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf() +
  theme_minimal() +
  scale_fill_manual(
    name = "Bd Detection",   # <- Color legend title
    values = c(
      "positive" = "#E69F00",  # Bd detected = orange
      "negative" = "#56B4E9",  # Bd not detected = blue
      "unknown" = "grey70"     # Unknown detection
    ),
    labels = c(
      "positive" = "Bd Positive",
      "negative" = "Bd Negative",
      "unknown" = "Bd Unknown"
    )
  ) +
  labs(fill = "Bd Detection") +
  geom_scatterpie_legend(
    pie_data_plot_clean$radius,
    x = 200, y = -55,
    n = 4,
    labeller = function(r) round((r * 2.5)^4)  # correct label back to sample number
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

#now try moving color legend.. or really moving the limits of the map

ggplot() +
  geom_sf(data = world_map, fill = "gray95", color = "white") +
  geom_scatterpie(
    data = pie_data_plot_clean,
    aes(x = X_jitter, y = Y_jitter, r = radius),
    cols = c("positive", "negative", "unknown"),
    color = "black", size = 0.3
  ) +
  coord_sf(
    xlim = c(-180, 180),
    ylim = c(-60, 80),
    expand = FALSE
  ) +
  theme_minimal() +
  scale_fill_manual(
    name = "Bd Detection",
    values = c(
      "positive" = "#E69F00",
      "negative" = "#56B4E9",
      "unknown" = "grey70"
    ),
    labels = c(
      "positive" = "Bd Positive",
      "negative" = "Bd Negative",
      "unknown" = "Bd Unknown"
    )
  ) +
  labs(fill = "Bd Detection") +
  geom_scatterpie_legend(
    pie_data_plot_clean$radius * 0.3,  # Make legend pies smaller
    x = 190, y = -55,                  # Carefully move right
    n = 4,
    labeller = function(r) round((r * 2.5)^4)
  ) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.margin = margin(10, 100, 10, 10),  # More space at right
    plot.clip = "off"   # <<<<<<<< prevent clipping the legend pies
  )


#plot Bd+/Bd- by continent

unique(merged_data_clean$diseaseDetected)

merged_data_clean <- merged_data_clean %>%
  mutate(
    diseaseDetected_clean = case_when(
      tolower(diseaseDetected) == "true"  ~ "positive",
      tolower(diseaseDetected) == "false" ~ "negative",
      TRUE ~ "unknown"
    )
  )

# joining genus and specific epithet in the same column
merged_data_clean$species <- paste(merged_data_clean$genus, 
                                   merged_data_clean$specificEpithet, sep = " ")
merged_data_clean <- subset(merged_data_clean, species != "Unknown sp.")
merged_data_clean <- subset(merged_data_clean, species != "unknown sp.")
merged_data_clean <- subset(merged_data_clean, species != "UNSAL NA")
merged_data_clean <- subset(merged_data_clean, species != "unrecorded sp.")
merged_data_clean <- subset(merged_data_clean, species != "NA NA")

length(unique(merged_data_clean$species))
# 2889

# data correct 
length(unique(merged_data_clean$species))

merged_data_clean$dados_corretos <- 
  merged_data_clean$diseaseTestedPositiveCount < merged_data_clean$individualCount

data_with_continent <- merged_data_clean %>%
  mutate(continent = countrycode(iso_a3, origin = "iso3c", destination = "continent"))

bd_summary <- data_with_continent %>%
  filter(diseaseDetected_clean %in% c("positive", "negative")) %>%
  group_by(continent, diseaseDetected_clean) %>%
  summarize(count = n(), .groups = "drop")

ggplot(bd_summary, aes(x = continent, y = count, fill = diseaseDetected_clean)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("positive" = "#E69F00", "negative" = "#56B4E9"),
    labels = c("Bd Positive", "Bd Negative"),
    name = "Bd Detection"
  ) +
  labs(x = "Continent", y = "Number of Samples") +
  theme_minimal()

#doesn't have N and S america separately..
#get clean continent column
merged_data_clean <- merged_data_clean %>%
  mutate(
    continent = countrycode(sourcevar = country, origin = "country.name", destination = "continent"),
    continent_clean = str_trim(str_to_title(continent))
  )

#check that it worked
unique(merged_data_clean$continent_clean)

#fix continents to include N and S America
merged_data_clean <- merged_data_clean %>%
  mutate(
    continent_clean = countrycode(sourcevar = country, origin = "country.name", destination = "continent")
  )

#check if this worked
unique(merged_data_clean$continent_clean)
#nope, still just Americas 

merged_data_clean <- merged_data_clean %>%
  mutate(
    continent_clean = case_when(
      continent == "Americas" & country %in% c("United States", "Canada", "Mexico", "Guatemala", "Honduras", "Belize", "El Salvador", "Nicaragua", "Costa Rica", "Panama") ~ "North America",
      continent == "Americas" & country %in% c("Brazil", "Argentina", "Peru", "Colombia", "Chile", "Venezuela", "Ecuador", "Bolivia", "Paraguay", "Uruguay", "Guyana", "Suriname") ~ "South America",
      continent != "Americas" ~ continent,  # Keep all other continent names intact
      TRUE ~ NA_character_  # If there's any case that doesn't match, set as NA
    )
  )

# Check the unique values in the continent_clean column to ensure "Americas" has been replaced correctly
unique(merged_data_clean$continent_clean)

bd_summary2 <- merged_data_clean %>%
  filter(diseaseDetected_clean %in% c("positive", "negative")) %>%
  group_by(continent_clean, diseaseDetected_clean) %>%
  summarize(count = n(), .groups = "drop")


ggplot(bd_summary2, aes(x = continent_clean, y = count, fill = diseaseDetected_clean)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("positive" = "#E69F00", "negative" = "#56B4E9"),
    labels = c("Bd Positive", "Bd Negative"),
    name = "Bd Detection"
  ) +
  labs(x = "Continent", y = "Number of Samples") +
  theme_minimal()

# Make sure to reference iso_a3 country codes for the mapping
merged_data_clean <- merged_data_clean %>%
  mutate(
    continent_clean = case_when(
      iso_a3 %in% c("USA", "CAN", "MEX", "GTM", "HND", "BLZ", "SLV", "NIC", "CRI", "PAN") ~ "North America",
      iso_a3 %in% c("BRA", "ARG", "PER", "COL", "CHL", "VEN", "ECU", "BOL", "PRY", "URY", "GUY", "SUR") ~ "South America",
      iso_a3 %in% c("PRI", "DMA", "TTO", "MSR", "CUB", "JAM", "GUF", "DOM", "BRB", "VCT", "GRD") ~ "Caribbean",
      continent != "Americas" ~ continent,  # Keep other continents intact
      TRUE ~ NA_character_  # In case there are missing values
    )
  )


bd_summary3 <- merged_data_clean %>%
  filter(diseaseDetected_clean %in% c("positive", "negative")) %>%
  group_by(continent_clean, diseaseDetected_clean) %>%
  summarize(count = n(), .groups = "drop")


ggplot(bd_summary3, aes(x = continent_clean, y = count, fill = diseaseDetected_clean)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("positive" = "#E69F00", "negative" = "#56B4E9"),
    labels = c("Bd Positive", "Bd Negative"),
    name = "Bd Detection"
  ) +
  labs(x = "Continent", y = "Number of Samples") +
  theme_minimal()

## remove captive individuals based on two columns
# specimen_disposition and organismremarks to 
unique(merged_data_clean$specimenDisposition)
# [1] ""          "collected" "Released"  "released"  "Captive"  
# [6] "Preserved" "preserved"

unique(merged_data_clean$organismRemarks)
# [1] ""                                 
# [2] "Wild"                             
# [3] "Captive"                          
# [4] "personal pet. wild caught from FL"

captive_comparison <- merged_data_clean %>%
  mutate(
    specimenDisposition_clean = tolower(trimws(specimenDisposition)),
    organismRemarks_clean = tolower(trimws(organismRemarks))
  ) %>%
  mutate(
    captive_specimen = specimenDisposition_clean == "captive",
    captive_remarks = organismRemarks_clean == "captive"
  ) %>%
  count(captive_specimen, captive_remarks)

captive_comparison

merged_data_clean <- merged_data_clean %>%
  filter(
    !grepl(
      "captive|pet",
      paste(specimenDisposition, organismRemarks),
      ignore.case = TRUE
    )
  )
nrow(merged_data_clean)
# 70786

unique(merged_data_clean$organismRemarks)
unique(merged_data_clean$specimenDisposition)

## exclude records collected prior to 1950
## remove museums before 1950 and museums without date
sort(unique(merged_data_clean$yearCollected))
unique(merged_data_clean$basisOfRecord)

merged_data_clean <- merged_data_clean %>%
  mutate(
    yearCollected_num = suppressWarnings(
      as.numeric(yearCollected)
    )
  ) %>%
  filter(
    # Exclude records collected before 1950
    is.na(yearCollected_num) | yearCollected_num >= 1950
  ) %>%
  filter(
    # Exclude museum specimens without collection date
    !(basisOfRecord == "PreservedSpecimen" &
        is.na(yearCollected_num))
  ) %>%
  select(-yearCollected_num)
nrow(merged_data_clean)
# 67804

# checking if there is any records without year
# merged_data_clean %>%
#   filter(
#     basisOfRecord == "PreservedSpecimen",
#     is.na(as.numeric(yearCollected)) |
#       trimws(yearCollected) == ""
#   ) %>%
#   nrow()

## filtering the dados corretos = FALSE (infected > individuals tested)
merged_data_clean <- merged_data_clean %>%
  filter(dados_corretos == TRUE)
nrow(merged_data_clean)
# 24952

n_distinct(merged_data_clean$species)
# 2323

## save the database
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")
write.csv(merged_data_clean, "./results/01_merged_data_clean.csv")



