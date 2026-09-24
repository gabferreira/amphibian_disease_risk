# merging the data
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect")

# sample output
list.files()
sample <-  read.csv("Samples_output.csv", sep = ",")
diagnostic <- read.csv("Diagnostics_output.csv", sep = ",")
c(colnames(diagnostic)==colnames(sample))
colnames(diagnostic)

# merging
merged_database <- merge(sample, diagnostic, by = "materialSampleID")

# joining genus and specific epithet in the same column
merged_database$species <- paste(merged_database$genus, 
                                 merged_database$specificEpithet, sep = " ")

length(unique(merged_database$species))
merged_database$dados_corretos <- merged_database$diseaseTestedPositiveCount < merged_database$individualCount
write.csv(merged_database, "database_merged_gabi.csv")


## species losed because they have incorrect data
# diseaseTestedPositiveCount were higher than individualCount

# head(merged_database[,c("species", "dados_corretos", "diseaseTestedPositiveCount",
#                         "individualCount")])

library(dplyr)

especies_perdidas <- merged_database %>%
  group_by(species) %>%
  summarise(
    tem_TRUE = any(dados_corretos == TRUE, na.rm = TRUE),
    tem_FALSE = any(dados_corretos == FALSE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(!tem_TRUE & tem_FALSE)
especies_perdidas

classificacao_especies <- merged_database %>%
  group_by(species) %>%
  summarise(
    tem_TRUE = any(dados_corretos == TRUE, na.rm = TRUE),
    tem_FALSE = any(dados_corretos == FALSE, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    status = case_when(
      tem_TRUE & tem_FALSE ~ "TRUE + FALSE",
      tem_TRUE & !tem_FALSE ~ "only TRUE",
      !tem_TRUE & tem_FALSE ~ "only FALSE",
      TRUE ~ "NA only"
    )
  )

table(classificacao_especies$status)

# Remove rows with missing coordinates
merged_database <- merged_database %>% filter(!is.na(decimalLongitude), !is.na(decimalLatitude))
length(unique(merged_database$species))