# getting continents based on coordinates
library(terra)
# install.packages(terra)

# dados
data <- read.csv("FINAL_merged_bycell_data_climate_FD_rich_family_prop_traits_CLEAN_cell_id.csv")
head(data)

# latitude e longitude
data$x
data$y
summary(data)

# 2. Converter para objeto espacial (ajuste nomes das colunas se precisar)
pts <- vect(data, geom = c("x", "y"), crs = "EPSG:4326", keepgeom = T)
plot(pts)

# 3. Carregar shapefile de países (Natural Earth)
# cont <- vect("F:/shapes_rasters/shapes/world_countries/countries.shp")
# plot(cont)
# unique(cont$contnnt)
cont <- vect("F:/shapes_rasters/shapes/ne_110m_admin_0_countries/ne_110m_admin_0_countries.shp")
plot(cont)
unique(cont$CONTINENT)


# 2. ALINHAMENTO DE PROJEÇÃO (Crucial!)
# Isso força os pontos a estarem no exato "lugar do mundo" que o mapa
pts_v <- project(pts, crs(cont))

# 3. CORREÇÃO DE GEOMETRIA
# Às vezes o shapefile de continentes tem erros invisíveis que travam a busca
cont_v <- makeValid(cont)

# 4. USO DO NEAREST (O 'nearest' ignora se o ponto está fora, ele busca o vizinho)
# Ele cria um novo objeto de pontos que já contém as colunas do continente
pontos_atribuidos <- nearest(pts_v, cont_v)

# 5. CONVERSÃO PARA TABELA
df_final <- as.data.frame(pontos_atribuidos)

# Verificação:
print(head(df_final))
print(sum(is.na(df_final$CONTINENT))) # Substitua pelo nome da sua coluna

# 1. Puxa os nomes dos continentes usando o índice 'to_id'
# Substitua CONTINENT pelo nome real da coluna se for diferente
pts$continente_extraido <- cont_v$CONTINENT[df_final$to_id]

# 2. Agora veja o resultado limpo (apenas as primeiras colunas e o resultado)
head(as.data.frame(pts))

unique(pts$continente_extraido)

write.csv(pts, "FINAL_merged_bycell_data_climate_FD_rich_family_prop_traits_CLEAN_cell_id_CONTINENT.csv", row.names = FALSE)
