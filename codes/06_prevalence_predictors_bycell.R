# summarizing BD by cell
library(terra)
library(dplyr)

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
data <- read.csv("05_deduplicated_merged_data_clean_subset_cell_id_FD_climate_rich.csv", 
                 header = T)
colnames(data)
head(data)
summary(data)
length(unique(data$species))
# [1] 2311

length(unique(data$cell_id))
# 5206

# any captive animal? No! :)
# unique(data$organismRemarks)
# unique(data$specimenDisposition)

# names(data)[
#   sapply(data, function(x) {
#     any(tolower(as.character(x)) == "captive", na.rm = TRUE)
#   })
# ]

# summarise by cell
cell_data <- data %>%
  group_by(cell_id) %>%
  summarise(
    n_infecteds_sum = sum(diseaseTestedPositiveCount, na.rm = TRUE),
    N_tested_sum = sum(individualCount, na.rm = TRUE),
    n_infecteds_mean = mean(diseaseTestedPositiveCount, na.rm = TRUE),
    N_tested_mean = mean(individualCount, na.rm = TRUE),
    richness_mean_bycell = mean(richness, na.rm = TRUE),
    # richness_sum_bycell = sum(richness, na.rm = TRUE),
    hfp2022 = mean(hfp2022, na.rm = TRUE),
    delta_tmax = mean(delta_tmax_preind, na.rm = TRUE),
    delta_prec = mean(delta_prec_preind, na.rm = TRUE),
    elevation = mean(elevation, na.rm = TRUE),
    preind_tmax = mean(preind_tmax, na.rm = T),
    historical_tmax = mean(historical_tmax, na.rm = T),
    historical_prec = mean(historical_prec, na.rm = T),
    preind_prec = mean(preind_prec, na.rm = T),
    # BodyLength_mm.y = mean(BodyLength_mm.y, na.rm = T),
    FDis = mean(RaoQ, na.rm = T),
    RaoQ = mean(RaoQ, na.rm = T),
    .groups = "drop"
  )
colnames(cell_data)
summary(cell_data)
colnames(data)

# calcular prevalencia e prevalencia ponderada por celula
cell_data <- cell_data |>
  dplyr::mutate(
    prevalence = n_infecteds_sum / N_tested_sum,
    # prevalence_pw = prevalence * log10(N_tested_sum),
    prevalence_pw = log10(N_tested_sum) * (n_infecteds_sum / N_tested_sum)
  )

plot(cell_data$richness_mean_bycell,
     cell_data$prevalence_pw,
     use = "complete.obs")

cor(cell_data$richness_mean_bycell,
     cell_data$prevalence_pw,
     use = "complete.obs")

summary(cell_data$prevalence_pw)
length(unique(cell_data$cell_id))

hist(cell_data$prevalence_pw)
any(is.infinite(cell_data$prevalence_pw))
any(is.na(cell_data$prevalence_pw))

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
write.csv(cell_data, "06_database_by_cell_filtered_deduplicated.csv")
