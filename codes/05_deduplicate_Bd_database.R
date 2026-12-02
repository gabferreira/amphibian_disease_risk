# Deduplicated database 
# deduplicate for same species, year, lat, long, 
# indiv tested and indiv collected

library(dplyr)

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
data <- read.csv("04_merged_data_clean_subset_cell_id_FD_climate_rich.csv", 
                 header = T)
colnames(data)
head(data)
summary(data)
nrow(data)
# 24160

# Deduplicate records
data_dedup <- data %>%
  distinct(
    species,
    collectorList,
    decimalLatitude,
    decimalLongitude,
    yearCollected,
    monthCollected,
    dayCollected,
    individualCount,
    diseaseTestedPositiveCount,
    .keep_all = TRUE
  )
nrow(data_dedup)
# 18637

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
write.csv(data_dedup, 
          "05_deduplicated_merged_data_clean_subset_cell_id_FD_climate_rich.csv", row.names = FALSE)
