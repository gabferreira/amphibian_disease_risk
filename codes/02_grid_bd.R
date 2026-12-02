setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")

list.files()

#packages
library(dplyr)
library(sf)
library(terra)

# 1. load the database
data <- read.csv("./results/01_merged_data_clean.csv", header = T, sep = ",")
head(data)
summary(data)


# # joining genus and specific epithet in the same column
# data$species <- paste(data$genus, data$specificEpithet, sep = " ")
# length(unique(data$species))

# number of species and genus evaluated
length(unique(data$species)) # 2323 species evaluated
length(unique(data$genus)) # 407 genus evaluated
table_teste <- data.frame(unique(data$species))

# species without coordinates
# Remove rows with missing coordinates
data_with_coordinates <- data %>% filter(!is.na(decimalLongitude), !is.na(decimalLatitude))
length(unique(data$species))

data_positive <- subset(data, data$diseaseDetected == "TRUE")
length(unique(data_positive$species)) # 1522 species evaluated
length(unique(data_positive$genus)) # 323 genus evaluated
length(unique(data_positive$decimalLatitude) & unique(data_positive$decimalLongitude))
table_positive <- data.frame(unique(data_positive$species))

# write.csv(data_positive, "data_merged_clean_positive_bd.csv")

# count the number of times each genus was evaluated
count_genus <- as.data.frame(table(data$genus))

# adjusting the column disease_detected important to calculate Bd prevalence
unique(data$diseaseDetected)
# # standardize the values in the column
# data$diseaseDetected <- gsub("True", "TRUE", data$diseaseDetected)
# data$diseaseDetected <- gsub("true", "TRUE", data$diseaseDetected)
# data$diseaseDetected <- gsub("false", "FALSE", data$diseaseDetected)
# data$diseaseDetected <- gsub("False", "FALSE", data$diseaseDetected)
# unique(data$diseaseDetected)

## OPTION 2
{
  # Clean Bd infection column
  data$diseaseDetected <- toupper(data$diseaseDetected)
  data$diseaseDetected[data$diseaseDetected == "TRUE"] <- TRUE
  data$diseaseDetected[data$diseaseDetected == "FALSE"] <- FALSE
  data$diseaseDetected <- as.logical(data$diseaseDetected)
  
  # Remove rows with missing coordinates
  data <- data %>% filter(!is.na(decimalLongitude), !is.na(decimalLatitude))
  length(unique(data$species))
  
  # Load reference raster
  ref_raster <- rast("F:/shapes_rasters/rasters/wc2.1_5m_elev/wc2.1_5m_elev.tif")
  plot(ref_raster)
  
  # Convert to SpatVector (terra format)
  data_vect <- vect(data, geom = c("decimalLongitude", "decimalLatitude"), 
                    crs = crs(ref_raster),
                    keepgeom = T)
  # plot(data_vect)
  
  # Get cell IDs where points fall
  data$cell_id <- cellFromXY(ref_raster, crds(data_vect))
  
  # Transform to a numeric 
  data$individualCount <- as.numeric(data$individualCount)
  
  setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")
  write.csv(data, "./results/02_merged_data_clean_subset_cell_id.csv")
  
  # Calculate Bd prevalence per cell
  bd_by_cell <- data %>%
    group_by(cell_id) %>%
    summarise(
      total_tested = sum(individualCount, na.rm = TRUE),
      total_positive = sum(individualCount[diseaseDetected == TRUE], na.rm = TRUE),
      prevalence = ifelse(total_tested > 0, total_positive / total_tested, NA)
    )
  
  # Create empty raster and insert prevalence values
  r_out <- setValues(rast(ref_raster), NA)
  r_out[bd_by_cell$cell_id] <- bd_by_cell$prevalence
  
  continent <- rast()
  
  # Plot the result
  library(viridis)
  plot(mask(r_out, ref_raster), main = "Global Bd Prevalence", col = viridis(100), 
       colNA = "lightgray", type = "continuous")
  # writeRaster(r_out, "Global_Bd_Prevalence_5min.tif")
}

unique(data$country)
