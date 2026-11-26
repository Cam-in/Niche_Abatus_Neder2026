################################################################################
###    PCA
###    Authors script: Dra. Camila Neder 
###          last changes: 14-09-2026
###  
###                   R-4.1.2    
################################################################################
#cat("\014")      # clear console
################################################################################
### STEP 1: Load packages
################################################################################
## First specify the packages of interest
packages <- c("readr","dplyr","sf","terra", "missMDA",
              "FactoMineR", "factoextra","ggplot2", "plotly")

## Now load or install&load all
if (!requireNamespace("pacman", quietly = TRUE)) install.packages("pacman")
pacman::p_load(char = packages, install = TRUE)
rm(packages)

################################################################################
### STEP 2: Load and clean biodata
################################################################################
biodata_file <- file.choose()  # Select the txt file
biodata <- read_delim(biodata_file, delim = "\t", locale = locale(decimal_mark = "."))

# Keep only coordinates and species identity
biodata_clean <- biodata %>%
  select(x, y, Clades) %>%
  filter(!is.na(x), !is.na(y), !is.na(Clades)) %>%
  mutate(across(c(x, y), as.numeric))

# Convert to spatial object
biodata_sf <- st_as_sf(biodata_clean, coords = c("x", "y"), crs = 4326)

################################################################################
### STEP 3: Load raster files
################################################################################
raster_files <- choose.files()  # Select all your environmental raster files
env_stack <- rast(raster_files)

################################################################################
### STEP 4:  Reproject & crop to South America + Antarctica
################################################################################
env_stack <- project(env_stack, "EPSG:4326")  # Ensure it is in WGS84
biodata_sf <- st_transform(biodata_sf, crs(env_stack))

################################################################################
### STEP 5:  Extract raster values
################################################################################
biodata_vect <- vect(biodata_sf)  # Convert to terra format
env_values <- terra::extract(env_stack, biodata_vect)
env_data <- cbind(biodata_clean, env_values[, -1])  # Combine with species info

################################################################################
### STEP 6: Filter target species
################################################################################
target_species <- c("agassizii", "cordatus", "Southamerican")
env_subset <- env_data %>% filter(Clades %in% target_species)
clades <- env_subset$Clades

# Keep only numeric environmental variables
env_numeric <- env_subset %>%
  select(where(is.numeric)) %>%
  select(-x, -y)  # Drop coordinates if still present

# Standardize
env_scaled <- scale(env_numeric)
rownames(env_subset) <- paste0("row", seq_len(nrow(env_subset)))
#assign name by row to further delete points with many NA and keep length & data association
impute_result <- missMDA::imputePCA(env_scaled) #impute optimal number of components
env_imputed <- impute_result$completeObs
rownames(env_imputed) <- rownames(env_subset) <- 1:nrow(env_subset)
stopifnot(all(rownames(env_imputed) %in% rownames(env_subset))) #verify names are kept and matching 1:1

clades_aligned <- env_subset[rownames(env_imputed), "Clades"] #align clades with imputed data, matching clade labels with the imputed environmental data used in the PCA.
#clades_aligned <- env_subset[match(rownames(env_imputed), rownames(env_subset)), "Clades"]
stopifnot(length(clades_aligned) == nrow(env_imputed)) #verify if row are same lenght to avoid errors

#to check if there are missing rownames in the process and loosing match. Values shoud me equal
nrow(env_imputed)
length(clades_aligned)

################################################################################
### STEP 7: PCA
################################################################################
pca_res <- FactoMineR::PCA(env_imputed, graph = FALSE) #without NA
plot(pca_res)

################################################################################
### STEP 8: Plot PCA with ellipses
################################################################################
fviz_pca_biplot(pca_res,
                habillage = as.factor(clades_aligned),       # group by clades
                addEllipses = TRUE,                          # add confidence ellipses
                ellipse.level = 0.95,
                palette = c("agassizii" = "#4CE600",         # custom color for agassizii
                            "cordatus" = "red",          # custom color for cordatus
                            "Southamerican" = "#CD950C"),    # custom color for Southamerican
                col.var = "black",                           # arrows color
                labelsize = 9,                               # text size in arrow
                arrowsize = 0.9,
                repel = TRUE,                               # turn off labels on points
                geom.ind = "point",                          # show points, not text
                #pointshape = 16,                             # filled shape (circle)
                pointsize = 3,                               # size of points
                title = "PCA Biplot: Environmental Niches by Clade")+
  scale_x_continuous(expand = expansion(mult = 0.20)) +
  scale_y_continuous(expand = expansion(mult = 0.20)) +
  coord_cartesian(clip = "off") +   # label no-cut
  
  theme_minimal() +
  theme(text = element_text(size = 16),
  plot.title = element_text(size = 18, face = "bold",hjust = 0.5),
  axis.title = element_text(size = 18), axis.text = element_text(size = 17),
  legend.title = element_text(size = 14), legend.text = element_text(size = 13),
  
  plot.margin = margin(t = 20,r = 40, b = 20,l = 40))

ggsave(filename = "PCA_2D_Plot.png",
  plot = p_PCA,
  width = 10,
  height = 10,
  units = "in",
  dpi = 300,
  bg = "white")

dev.off()

################################################################################
### STEP 9: PC1 & PC2 Contributions
################################################################################
var_contrib <- factoextra::get_pca_var(pca_res)$contrib

#Top 10 of main contributors by dimensions, order in the PC1
top10_PC1 <- head(var_contrib[order(var_contrib[,1], decreasing = TRUE), ], 10)
write.csv(top10_PC1, "top10_PC1_contributors.csv", row.names = TRUE)

#Top 3 main contributors in PC1
rownames(var_contrib)[order(var_contrib[,1], decreasing = TRUE)][1:3]
#Top 3 main contributors in PC2
rownames(var_contrib)[order(var_contrib[,2], decreasing = TRUE)][1:3]
#Top 3 main contributors in PC3
rownames(var_contrib)[order(var_contrib[,3], decreasing = TRUE)][1:3]

# Save Main contributor for 3D PCA Plot
variable_PC1 <- rownames(var_contrib)[order(var_contrib[,1], decreasing = TRUE)][1]
variable_PC2 <- rownames(var_contrib)[order(var_contrib[,2], decreasing = TRUE)][1]
variable_PC3 <- rownames(var_contrib)[order(var_contrib[,3], decreasing = TRUE)][1]

################################################################################
### STEP 10: PCA 3D with contributed dimensions
################################################################################
pca_coords <- as.data.frame(pca_res$ind$coord[, 1:3])
pca_coords$Clades <- clades_aligned

plot_ly(pca_coords, 
        x = ~Dim.1, 
        y = ~Dim.2, 
        z = ~Dim.3, 
        color = ~Clades, 
        colors = c("agassizii" = "#4CE600",
                   "cordatus" = "red",
                   "Southamerican" = "#CD950C"),
        type = "scatter3d", 
        mode = "markers") %>%
  layout(scene = list(
    xaxis = list(title = paste0("PC1 - ", variable_PC1)),
    yaxis = list(title = paste0("PC2 - ", variable_PC2)),
    zaxis = list(title = paste0("PC3 - ", variable_PC3)))) %>%
  layout(title = "PCA 3D: Environmental Niches by Clade")

