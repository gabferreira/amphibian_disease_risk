### continents
library(dplyr)

# dados
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
data_bycell <- read.csv("07_database_by_cell_filtered_deduplicated_predictors.csv")
head(data_bycell)

data_continents <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results/05_deduplicated_merged_data_clean_subset_cell_id_FD_climate_rich.csv")
sum(duplicated(data_bycell$cell_id))
sum(duplicated(data_continents$cell_id))

# Check whether any cell has more than one continent
data_continents_unique %>%
  count(cell_id) %>%
  filter(n > 1)

## We already obtained continents in script 01_Global Bd data 2 - cleaned.R
# so lets just change caribbean to north america
# and call it continente_extraido to match the last version of our database
unique(data_continents$continent)
unique(data_continents$continent_clean)

# replace caribbean with north america
data_continents$continent_clean <- gsub("Caribbean", "North America",
                                        data_continents$continent_clean)
unique(data_continents$continent_clean)

# remove point of north america that is on asia
data_continents <- data_continents[data_continents$eventID != "51d522c0d6c01718687723320d328ece", ]

# keep one line by cell
data_continents_unique <- data_continents %>%
  distinct(cell_id, continent_clean)

## merge with the database with predictors and bd by cell
data_bycell_continent <- data_bycell %>%
  left_join(
    data_continents_unique,
    by = "cell_id"
  )

# plot
pts <- vect(data_bycell_continent, geom = c("x",
                           "y"), 
            crs = "EPSG:4326", keepgeom = T)

continent_colors <- c(
  "Africa" = "#E69F00",
  "Asia" = "#56B4E9",
  "Europe" = "#009E73",
  "North America" = "#CC79A7",
  "South America" = "#D55E00",
  "Oceania" = "#0072B2"
)

plot(
  pts,
  col = continent_colors[pts$continent_clean],
  pch = 16,
  cex = 0.6
)

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
write.csv(pts, 
          "08_database_by_cell_filtered_deduplicated_pred_cont.csv", 
          row.names = FALSE)
