# Definir o diretório de trabalho
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")

# Carregar os pacotes necessários
library(terra)
library(dplyr)

# Carregar o raster delta
delta_pres_fut <- rast("F:/Manuscritos_em_producao/Manuscritos_publicados/Manuscrito_Kelly_Zamudio_Cold_spots/resu/Temperature_anomaly/delta_tmax_1960_2050.tif")
plot(delta_pres_fut)

# elevation
elevation <- rast("F:/shapes_rasters/rasters/wc2.1_5m_elev/wc2.1_5m_elev.tif")
plot(elevation)

# human footprint
hft <- rast("F:/shapes_rasters/rasters/human_footprint_mu_etal_2022/hfp2022/hfp2022.tif")
plot(hft)

# pre industrial TMAX
library(terra)
# Caminho da pasta onde estão os arquivos .bil
path <- "F:/shapes_rasters/rasters/raw # tasmax_MIROC_piControl(1760)"
# Lista todos os arquivos .bil
files <- list.files(path, pattern = "\\.bil$", full.names = TRUE)
# Lê todos os rasters
r_list <- lapply(files, rast)
# Empilha
r_stack <- rast(r_list)
# Calcula a média
preind <- mean(r_stack, na.rm = TRUE)
plot(preind)

# pre industrial PRECIPITATION
library(terra)
# Caminho da pasta onde estão os arquivos .bil
pathp <- "F:/shapes_rasters/rasters/raw # pr_MIROC_piControl(1760)"
# Lista todos os arquivos .bil
filesp <- list.files(pathp, pattern = "\\.bil$", full.names = TRUE)
# Lê todos os rasters
r_listp <- lapply(filesp, rast)
# Empilha
r_stackp <- rast(r_listp)
# Calcula a média
preind_prec <- mean(r_stackp, na.rm = TRUE)
plot(preind_prec)

# 1990 pos industrial TMAX
path2 <- "F:/shapes_rasters/rasters/raw # tasmax_MIROC_Historical(1900-1949)"
# Lista todos os arquivos .bil
files2 <- list.files(path2, pattern = "\\.bil$", full.names = TRUE)
# Lê todos os rasters
r_list2 <- lapply(files2, rast)
# Empilha
r_stack2 <- rast(r_list2)
# Calcula a media
historical <- mean(r_stack2, na.rm = TRUE)
plot(historical)

# 1990 pos industrial PRECIPITATION
path2p <- "F:/shapes_rasters/rasters/raw # pr_MIROC_Historical(1900-1949)"
# Lista todos os arquivos .bil
files2p <- list.files(path2p, pattern = "\\.bil$", full.names = TRUE)
# Lê todos os rasters
r_list2p <- lapply(files2p, rast)
# Empilha
r_stack2p <- rast(r_list2p)
# Calcula a media
historical_prec <- mean(r_stack2p, na.rm = TRUE)
plot(historical_prec)

# raster riqueza de anfibios da IUCN
rich_iucn <- rast("F:/shapes_rasters/rasters/Amphibians_SR_2025/Amphibians_SR_2025.tif")
plot(rich_iucn)


# Reprojetar o hfp para a mesma projeção do delta
hft_reproj <- project(hft, delta_pres_fut)

preind_reproj <- project(preind, delta_pres_fut)
historical_reproj <- project(historical, delta_pres_fut)
historical_prec_reproj <- project(historical_prec, delta_pres_fut)
preind_prec_reproj <- project(preind_prec, delta_pres_fut)

rich_reproj_iucn <- project(rich_iucn, delta_pres_fut)
values(rich_reproj_iucn) <- values(round(rich_reproj_iucn)) # arredondando valores

plot(rich)
plot(rich_iucn)
plot(rich_reproj_iucn)

# Conferir o resultado
hft_reproj
preind_reproj
plot(hft_reproj)
plot(preind_reproj)

# mask 
preind_tmax_reproj <- mask(preind_reproj, delta_pres_fut)
# dpreind_reproj <- mask(dpreind_reproj, delta_pres_fut)
historical_tmax_reproj <- mask(historical_reproj, delta_pres_fut)
historical_prec_reproj <- mask(historical_prec_reproj, delta_pres_fut)
preind_prec_reproj <- mask(preind_prec_reproj, delta_pres_fut)
plot(historical_tmax_reproj)
plot(preind_tmax_reproj)
# plot(dpreind_reproj)
plot(historical_prec_reproj)
plot(preind_prec_reproj)

# arrumando os nomes
names(delta_pres_fut) <- "delta_pres_fut"
names(preind_tmax_reproj) <- "preind_tmax"
names(historical_tmax_reproj) <- "historical_tmax"
names(preind_prec_reproj) <- "preind_prec"
names(historical_prec_reproj) <- "historical_prec" 
names(elevation) <- "elevation"
names(hft_reproj) <- "hfp2022"
names(rich_reproj_iucn) <- "richness"

# ================================================
# Carregar os dados de BD
data <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results/03_merged_data_clean_subset_cell_id_FD.csv", 
                 sep = ",", 
                 fileEncoding="latin1")
head(data)
View(as.data.frame(colnames(data)))

# plotando
pontos <- vect(data, geom = c("decimalLongitude", "decimalLatitude"), 
               crs = "+proj=longlat +datum=WGS84", keepgeom = TRUE)
plot(pontos, col = "black", cex = 0.5)

# plot(pontos, add = T, col = "black", cex = 0.3)

# Extrair os dados climáticos do raster delta para os pontos
library(terra)
data_climatic_rich <- terra::extract(c(rich_reproj_iucn,
                                     delta_pres_fut,
                                     preind_tmax_reproj,
                                     historical_tmax_reproj,
                                     preind_prec_reproj,
                                     historical_prec_reproj,
                                     hft_reproj,
                                     elevation), pontos,  bind = T, id = T)
# data_delta <- data_delta[-1]

# Combinar os dados extraídos com a planilha original
data_combined <- as.data.frame(data_climatic_rich)
# cor(data_combined$richness, data_combined$richness.1, use = "complete.obs")

# Testando se os cells id sao iguais com a planilha de FDis
# data_combined$cell_id_2 <- cellFromXY(delta_pres_fut, 
#                                       crds(pontos))
# all.equal(data_combined$cell_id_2, data_combined$cell_id)
# summary(data_combined)
# data_combined$cell_id_2 <- NULL

# CALCULATING DELTA PRE INDUSTRIAL PRESENT
data_combined$delta_tmax_preind <- data_combined$historical_tmax - 
  data_combined$preind_tmax
data_combined$delta_prec_preind <- data_combined$historical_prec - 
  data_combined$preind_prec

# Visualizar os dados combinados
head(data_combined)

# salvando a planilha
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")
write.csv(data_combined, "./results/04_merged_data_clean_subset_cell_id_FD_climate_rich.csv")

# salvando uma planilha clean so com o que vamos usar daqui pra frente
(colnames(data_combined))

# mantive apenas nome de especies, infected numbers, tested number,
# lat e long, traits e dados climaticos
# colnames(data_combined)
# data_combined_clean <- data_combined[,c("cell_id",
#                                         "eventID", "individualCount",
#                                         "diseaseTestedPositiveCount",
#                                         "diseaseDetected",
#                                          "decimalLongitude",
#                                         "decimalLatitude",
#                                         "species" ,"RaoQ", "hfp2022",
#                                         "historical_tmax", "preind_prec",
#                                         "historical_prec", "elevation",
#                                         "richness","cell_id_2", 
#                                         "delta_tmax_preind", 
#                                         "delta_prec_preind")]
# 
# (colnames(data_combined_clean))
# write.csv(data_combined_clean, "merged_data_clean_climate_FD_rich_CLEAN_cell_id.csv")
# length(unique(data_combined_clean$species))
