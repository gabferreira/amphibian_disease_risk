# functional diversity index
library(dplyr)
library(tibble)
library(terra)

# ===============================
# Bd database cell id
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")

bd_cell <- read.csv("02_merged_data_clean_subset_cell_id.csv", sep = ",")
head(bd_cell)
colnames(bd_cell)
length(unique(bd_cell$species))
View(as.data.frame(unique(bd_cell$species)))


bd_points <- vect(
  bd_cell,
  geom = c("decimalLongitude", "decimalLatitude"),
  crs = "EPSG:4326",
  keepgeom = TRUE
)
bd_points$cell_id
plot(bd_points)

# ===============================
# Traits tetrapod
herpeto_traits <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/traits/TetrapodTraits_1.0.csv", sep = ",")
head(herpeto_traits)
herpeto_traits <- subset(herpeto_traits, 
                         herpeto_traits$Class == "Amphibia")

# ===============================
# Resolver nomes no GBIF backbone
# install.packages(c("rgbif", "curl", "httr"))
# library(rgbif)
# 
# # Padronizar nomes (tirar underscore e espaços extras)
# herpeto_traits <- herpeto_traits %>%
#   mutate(
#     Scientific.Name = gsub("_", " ", Scientific.Name),
#     Scientific.Name = trimws(Scientific.Name)
#   )
# species_traits <- unique(herpeto_traits$Scientific.Name)
# 
# # essa parte aqui leva mais ou menos uma hora
# resolved_list <- lapply(species_traits, function(x) {
#   tryCatch(
#     name_backbone(name = x),
#     error = function(e) return(NULL)
#   )
# })
# beepr::beep()
# 
# resolved_gbif <- bind_rows(resolved_list)
# 
# # Transformar em dataframe
# resolved_gbif <- as.data.frame(resolved_gbif)
# write.csv(resolved_gbif, "resolved_gbif.csv")
# 
# colnames(resolved_gbif)
resolved_gbif <- read.csv("resolved_gbif.csv", header = T)


# ver quais nomes mudaram e quais ficaram iguais
tax_match <- resolved_gbif %>%
  mutate(
    accepted_name = ifelse(!is.na(species),
                           species,
                           scientificName)
  ) %>%
  select(verbatim_name, accepted_name, matchType, status)

# juntar as planilhas de nomes corrigidos e herpeto traits
herpeto_traits <- herpeto_traits %>%
  left_join(tax_match,
            by = c("Scientific.Name" = "verbatim_name"), keep = T)

herpeto_traits <- herpeto_traits %>%
  mutate(
    species_std = ifelse(is.na(accepted_name),
                         Scientific.Name,
                         accepted_name)
  )

# Converter de volta para underscore (pra bater com IUCN)
herpeto_traits$species_std <- gsub(" ", "_", herpeto_traits$species_std)

# ===============================
# IUCN shapefiles for amphibia
iucn <- vect("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/redlist_species_data_361b4758-e5bf-407e-b19a-41436bad1e39/data_0.shp")
iucn2 <- vect("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/redlist_species_data_361b4758-e5bf-407e-b19a-41436bad1e39/data_1.shp")

# juntar os dois shapefiles
iucn_all <- rbind(iucn, iucn2)
rm(iucn)
rm(iucn2)
iucn_all$species_name <- gsub(" ", "_", iucn_all$SCI_NAME)
iucn_all$species_name <- trimws(iucn_all$species_name)
# View(as.data.frame(setdiff(unique(herpeto_traits$species_std),
                                  # unique(iucn_all$species_name))))

# ================================
# unindo os dados com o herpeto traits
# traits_shapefiles <- merge(herpeto_traits, iucn_all,
#                     by.y="species_name", by.x = "species_std", 
#                     all.x = T)
# sum(is.na(traits_shapefiles$Diu))
# length(unique(herpeto_traits$species_std))
# length(unique(traits_shapefiles$species_std))


# ====================================
# veja quais shapefiles interseccionam com os pontos de Bd
library(terra)
crs(iucn_all)

# ver quais shapes que tocam as coordenadas com dados de BD
species_hits <- relate(iucn_all, bd_points,
                        relation = "intersects")

# Transformar isso em tabela especie × celula
which_hits <- which(species_hits, arr.ind = TRUE)

species_hits_df <- data.frame(
  species_name = iucn_all$SCI_NAME[which_hits[,1]],
  cell_id = bd_points$cell_id[which_hits[,2]]
)
nrow(species_hits_df)

# remover duplicatas
species_hits_df$species_name <- gsub(" ", "_", species_hits_df$species_name)
species_hits_df$species_name <- trimws(species_hits_df$species_name)

species_hits_df <- unique(species_hits_df)

nrow(species_hits_df)

# ===============================
# Remover especies sem traits

#  Selecionar apenas traits que serao usados
traits_mat <- herpeto_traits %>%
  select(
    species = species_std,
    BodyLength_mm,
    BodyMass_g,
    Family,
    Diu, Noc,
    Fos, Ter, Aqu, Arb, Aer
    # starts_with("MajorHabitat_")
  )

# Antes de montar a matriz:
species_hits_df <- species_hits_df[
    species_hits_df$species_name %in% traits_mat$species,
  ]

colnames(species_hits_df)
length(unique(species_hits_df$species_name))

head(traits_mat)

# remover species duplicadas
herpeto_traits <- herpeto_traits[!duplicated(herpeto_traits$species), ]
rownames(herpeto_traits) <- herpeto_traits$species

# =======================================
# match species hits df e traits

library(Matrix)

comm_sparse <- sparseMatrix(
  i = as.numeric(factor(species_hits_df$cell_id)),
  j = as.numeric(factor(species_hits_df$species_name)),
  x = 1
)

# Definir nomes corretamente
rownames(comm_sparse) <- levels(factor(species_hits_df$cell_id))
colnames(comm_sparse) <- levels(factor(species_hits_df$species_name))

dim(comm_sparse)

# Agora alinhar com traits
common_species <- intersect(colnames(comm_sparse), traits_mat$species)

comm_sparse <- comm_sparse[, common_species]
traits_mat <- traits_mat[common_species, ]

all(colnames(comm_sparse) == rownames(traits_mat))

summary(rowSums(comm_sparse))

# remover celulas com apenas 1 especie
comm_sparse <- comm_sparse[rowSums(comm_sparse) > 1, ]

# =======================================
# calculate functional dispersion
library(FD)

# species 
comm_sparse <- comm_sparse[, colSums(comm_sparse) > 0]
traits_mat <- traits_mat[colnames(comm_sparse), ]
all(colnames(comm_sparse) == rownames(traits_mat))

Sys.time()
# [1] "2026-02-19 16:54:05 -03"
fd_results <- dbFD(
  x = traits_mat,
  a = as.matrix(comm_sparse),
  stand.x = TRUE,
  w.abun = FALSE
)
Sys.time()
beepr::beep(9)
saveRDS(fd_results, "fd_results.rds")
Sys.time()
# [1] "2026-02-20 07:11:02 -03"

fd_results <- readRDS("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results/fd_results.rds")

FDis_cell <- data.frame(
  cell_id = rownames(comm_sparse),
  FDis    = fd_results$FDis
)
summary(FDis_cell)

length(unique(bd_cell$cell_id))

Rao_cell <- data.frame(
  cell_id = rownames(comm_sparse),
  RaoQ    = fd_results$RaoQ
)
summary(Rao_cell)

# correlacao
cor(FDis_cell$FDis, Rao_cell$RaoQ)
# [1] 0.9625116
# 0.983062 # com novos dados apos filtragens

# juntando os resultados do FDis com a planilha geral
data_fdis <- merge(bd_cell, FDis_cell, "cell_id")
data_fdis <- merge(data_fdis, Rao_cell, "cell_id")

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")
write.csv(data_fdis, "./results/03_merged_data_clean_subset_cell_id_FD.csv")
length(unique(data_fdis$species)) # 2311 species
