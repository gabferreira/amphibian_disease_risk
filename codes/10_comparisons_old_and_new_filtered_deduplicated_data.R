# testando se os dados dps da filtragem batem com os dados apos a filtragem
# para isso pensei em fazer um merge pelo cell_id da nova planilha que fiz 
# e da planilha antiga que ja tinha, mas mantendo apenas as cell_id que ficam 
# apos filtragem
library(dplyr)

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
data_filtered <- read.csv("08_database_by_cell_filtered_deduplicated_pred_cont.csv")

data_old <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/FINAL_merged_bycell_data_climate_FD_rich_family_prop_traits_CLEAN_cell_id_CONTINENT_REALM.csv")

data_combined <- inner_join(
  data_filtered[,-c(1,3)],
  data_old[,-c(1,3)],
  by = "cell_id",
  suffix = c("_new", "_old")
)

common_cols <- setdiff(
  intersect(names(data_filtered[,-c(1,3)]), names(data_old[,-c(1,3)])),
  "cell_id"
)

comparison <- map_dfr(common_cols, function(col) {
  
  new <- data_combined[[paste0(col, "_new")]]
  old <- data_combined[[paste0(col, "_old")]]
  
  tibble(
    variable = col,
    different_values = sum(
      (is.na(new) != is.na(old)) |
        (!is.na(new) & !is.na(old) & new != old)
    )
  )
})

comparison

all(comparison$different_values == 0)

differences <- map_dfr(common_cols, function(col) {
  
  new <- data_combined[[paste0(col, "_new")]]
  old <- data_combined[[paste0(col, "_old")]]
  
  different <- (is.na(new) != is.na(old)) |
    (!is.na(new) & !is.na(old) & new != old)
  
  tibble(
    cell_id = data_combined$cell_id[different],
    variable = col,
    new_value = as.character(new[different]),
    old_value = as.character(old[different])
  )
})

differences
unique(differences$variable)

cor(data_combined$prevalence_new, data_combined$prevalence_old)
cor(data_combined$prevalence_pw_new, data_combined$prevalence_pw_old)


library(dplyr)
library(purrr)

comparison_stats <- map_dfr(common_cols, function(col) {
  
  new <- data_combined[[paste0(col, "_new")]]
  old <- data_combined[[paste0(col, "_old")]]
  
  valid <- complete.cases(new, old)
  
  new <- new[valid]
  old <- old[valid]
  
  # Spearman correlation
  correlation <- cor.test(
    new, old,
    method = "spearman",
    exact = FALSE
  )
  
  # Paired Wilcoxon test
  wilcox <- wilcox.test(
    new, old,
    paired = TRUE,
    exact = FALSE
  )
  
  tibble(
    variable = col,
    n = length(new),
    spearman_r = unname(correlation$estimate),
    correlation_p = correlation$p.value,
    mean_difference = mean(new - old),
    median_difference = median(new - old),
    RMSE = sqrt(mean((new - old)^2)),
    wilcoxon_p = wilcox$p.value
  )
})

comparison_stats
