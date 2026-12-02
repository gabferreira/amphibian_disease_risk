library(dplyr)
library(tibble)
library(terra)

# ===============================
# Bd database by cell
setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk")

bd_cell <- read.csv("./results/06_database_by_cell_filtered_deduplicated.csv", sep = ",")
head(bd_cell)
colnames(bd_cell)
length(unique(bd_cell$species))

# # raster de referencia, poderia ser qualquer variavel ambiental
elevation <- rast("F:/shapes_rasters/rasters/wc2.1_5m_elev/wc2.1_5m_elev.tif")
plot(elevation)

# A função xyFromCell vai gerar uma matriz com duas colunas: x (longitude) e y (latitude)
# Estou assumindo que a coluna no seu bd_cell se chama "cell_id"
coordenadas <- xyFromCell(elevation, bd_cell$cell_id)

# Agora é só colar (bind) essas novas colunas no seu data frame original
bd_cell <- cbind(bd_cell, coordenadas)

# Dê uma olhada no cabeçalho para confirmar se as colunas "x" e "y" foram adicionadas
head(bd_cell)
# 
# # transforma em objeto espacial
pts <- vect(
  bd_cell,
  geom = c("x", "y"),
  crs  = "EPSG:4326", keepgeom = T
)

plot(pts, cex = 0.001)

# ===============================
# Traits tetrapod
herpeto_traits <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/traits/TetrapodTraits_1.0.csv", sep = ",")
head(herpeto_traits)
herpeto_traits <- subset(herpeto_traits, 
                         herpeto_traits$Class == "Amphibia")

# ===============================
# Resolver nomes no GBIF backbone
# install.packages(c("rgbif", "curl", "httr"))
library(rgbif)

# Padronizar nomes (tirar underscore e espaços extras)
herpeto_traits <- herpeto_traits %>%
  mutate(
    Scientific.Name = gsub("_", " ", Scientific.Name),
    Scientific.Name = trimws(Scientific.Name)
  )
species_traits <- unique(herpeto_traits$Scientific.Name)

# essa parte aqui leva mais ou menos uma hora
# salvei o arquivo pra nao ter que rodar todas as vezes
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
resolved_gbif <- read.csv("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/resolved_gbif.csv", header = T)
head(resolved_gbif)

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

# substituir o nome quando foi atualizado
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

# ver quais shapes que tocam as coordenadas com dados de BD
species_hits <- relate(iucn_all, pts,
                       relation = "intersects")
# Transformar isso em tabela especie × celula
which_hits <- which(species_hits, arr.ind = TRUE)

species_hits_df <- data.frame(
  species_name = iucn_all$SCI_NAME[which_hits[,1]],
  cell_id = bd_cell$cell_id[which_hits[,2]]
)
nrow(species_hits_df)
rm(iucn_all)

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

# Antes de montar a matriz, remover species da iucn sem traits
species_hits_df <- species_hits_df[
  species_hits_df$species_name %in% traits_mat$species,
]

library(tidyr)

# juntar especie × celula com familia e traits
species_traits_cell <- species_hits_df %>%
  left_join(
    traits_mat %>% select(species, Family,
                          BodyLength_mm,
                          BodyMass_g,
                          Diu, Noc,
                          Fos, Ter, Aqu, Arb, Aer),
    by = c("species_name" = "species")
  )

# separando para familia pois vamos usar 0 ou 1 para familia e proporcao pra traits
# transformar em formato wide (famílias como colunas)
family_matrix <- with(
  species_traits_cell[!is.na(species_traits_cell$Family), ],
  table(cell_id, Family
        #Diu, Noc,
        #Fos, Ter, Aqu, Arb, Aer
  )
)
head(family_matrix)

# presence absence to family
family_matrix[family_matrix > 0] <- 1
family_matrix <- as.data.frame.matrix(family_matrix)
family_matrix$cell_id <- rownames(family_matrix)

### join the family matrix and bd data
# bd_data_cell <- read.csv("merged_data_clean_climate_FD_rich_CLEAN_cell_id.csv")

# merge tables
bd_data_cell_family <- merge(bd_cell, family_matrix,
                             by.x = "cell_id",
                             by.y = "cell_id", all.x = T)

###### proportion for each trait
library(dplyr)

# juntar especie × celula com trait
species_trait_cell <- species_hits_df %>%
  left_join(
    traits_mat %>% select(species,
                          BodyLength_mm,
                          BodyMass_g,
                          Diu, Noc,
                          Fos, Ter, Aqu, Arb, Aer),
    by = c("species_name" = "species")
  )
summary(species_trait_cell)

# garantir espécie por célula
df <- species_trait_cell %>%
  distinct(cell_id, species_name, .keep_all = TRUE)

# calcular riqueza por célula
richness_cell <- df %>%
  group_by(cell_id) %>%
  summarise(richness = n(), .groups = "drop")

# proporcao de traits por celula
prop_traits_cell <- df %>%
  group_by(cell_id) %>%
  summarise(
    BodyLength_mm_mean = mean(BodyLength_mm, na.rm = TRUE),
    BodyMass_g_mean = mean(BodyMass_g, na.rm = TRUE),
    Diu_prop = mean(Diu, na.rm = TRUE),
    Noc_prop = mean(Noc, na.rm = TRUE),
    Fos_prop = mean(Fos, na.rm = TRUE),
    Ter_prop = mean(Ter, na.rm = TRUE),
    Aqu_prop = mean(Aqu, na.rm = TRUE),
    Arb_prop = mean(Arb, na.rm = TRUE),
    Aer_prop = mean(Aer, na.rm = TRUE),
    .groups = "drop"
  )

# merge tables
bd_data_cell_family_traits <- merge(bd_data_cell_family, prop_traits_cell,
                                    by.x = "cell_id",
                                    by.y = "cell_id", all.x = T)

setwd("F:/Manuscritos_em_producao/Manuscrito_Kelly_dilution_effect/amphibian_disease_risk/results")
write.csv(bd_data_cell_family_traits,
          "07_database_by_cell_filtered_deduplicated_predictors.csv")

# write.csv(bd_data_cell_family_traits,
# "FINAL_merged_bycell_data_climate_FD_rich_family_prop_traits_CLEAN_cell_id.csv")
