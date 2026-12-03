## Prepare species habitat layers
##
## Written by Carina Rauen Firkowski
## Modified by Andrew Habrich

## Description:
## This script prepares the resistance layer based on a crosswalk table between
## LULC classes and resistance values. If available, the resistance layer is 
## complemented with the species' habitat model by classify as low resistance 
## pixels of LULC classes representing good habitat that overlap with predicted
## suitable habitat based on the model.
##
## Note:
## The habitat model step currently only works for the short-eared owl.
## Forest (LULC class 2) starts from one resistance value per species; species
## with a column in age_res_penalty.csv and/or cover_type_res_penalty.csv get
## rank penalties (doubling steps: resistance x 2^penalty) added on forest
## pixels by age class and/or cover type (deciduous, mixed, coniferous).
##
## Adding a species: add a column named with its species code to
## lulc_res_reclass.csv (one resistance value per LULC class, no blanks),
## optionally a column to age_res_penalty.csv and/or
## cover_type_res_penalty.csv, and add the code to spp_list below.
##
## Outputs:
## - tif, species-specific resistance raster at modelling extent
##   (res_model_{species}.tif), read by the Analysis scripts 02, 04 and 07



# Setup environment ------------------------------------------------------------ 

# Load constants
source(file.path("Scripts", "Preprocessing", "0-constants.R"))

# Load LULC map
lulc_raster <- rast(file.path(output_dir, "lulc_road_model.tif"))

# Load age class map
age_raster <- rast(file.path(output_dir, "age_model.tif"))

# Load forest cover type map (forest pixels only:
# 1 = deciduous, 2 = mixed, 3 = coniferous)
cover_type_raster <- rast(file.path(output_dir, "cover_type_model.tif"))



# Pre-process habitat data -----------------------------------------------------

# List of species with MQH raster
mqh_list <- c("ASFL")

# Get resistance from habitat models
# NOTE: Code below needs to be generalized before implementing loop 
#for(spp in mqh_list){
  
# Load habitat suitability map for the short-eared owl (Asio flammeus)
spp_mqh <- st_read(
  dsn = file.path(spatial_dir, "MQH", "MQH_HibouDesMarais_SHP"), 
  layer = "MQH_HibouDesMarais_s"
)

# Mask to modelling extent
mqh_model <- model_mask_shp(spp_mqh) %>%
  st_transform(target_crs)

# Rasterize habitat suitability classes
# NOTE: 0 = Hors zone, 1 = Non propice, 2 = Peu propice, 3 = Propice, and
#       4 = Très propice
mqh_raster <- rasterize(
  mqh_model, template_raster, field = "GRIDCODE")

# Keep suitable classes and set rank = 0
habitat_rank <- classify(
  mqh_raster,
  rcl = matrix(c(0, NA,
                 1, NA,
                 2, NA,
                 3, 0,
                 4, 0), ncol = 2, byrow = TRUE))

# Get LULC classes that overlap with suitable habitat
lulc_habitat <- mask(lulc_raster, habitat_rank)

# Reclass overlap of grassland/open wetlands and habitat to top rank
habitat_grassland <- ifel(lulc_habitat == 7, 0, NA)
habitat_wet_open <- ifel(lulc_habitat == 31, 0, NA)

# Combine and convert to resistance (resistance = 2^rank)
habitat_res_model <- 2^merge(habitat_grassland, habitat_wet_open)

#}



# Resistance -------------------------------------------------------------------

# Load LULC to resistance crosswalk
res_reclass_table <- read.csv(
  file.path(tabular_dir, "Crosswalks", "lulc_res_reclass.csv"),
  header = TRUE
)

# Load age penalty crosswalk
age_penalty_table <- read.csv(
  file.path(tabular_dir, "Crosswalks", "age_res_penalty.csv"),
  header = TRUE
)

# Load forest cover type penalty crosswalk
type_penalty_table <- read.csv(
  file.path(tabular_dir, "Crosswalks", "cover_type_res_penalty.csv"),
  header = TRUE
)

# Species list
#spp_list <- c("ASFL", "AQCH", "DOOR", "DRPI", "MAAM")
spp_list <- c("DRPI")

# Get resistance layer for each species
for(spp in spp_list){

  # Skip species without a complete column in the resistance crosswalk
  if(!spp %in% names(res_reclass_table) || anyNA(res_reclass_table[[spp]])){
    warning(spp, ": missing or incomplete column in lulc_res_reclass.csv -- skipping.")
    next
  }

  # Get column for target species
  spp_id <- which(colnames(res_reclass_table) == spp)
  
  # Reclassify LULC map into resistance
  res_model <- classify(
    x = lulc_raster, 
    rcl = res_reclass_table[,c(1, spp_id)]
    )
  
  # If habitat model is available for target species
  if(spp %in% mqh_list){
    # Complement resistance layer with habitat information
    res_model <- merge(habitat_res_model, res_model)
  }
  
  # Forest penalties (age class and/or cover type), in rank (doubling) steps.
  # Each table is optional per species; the penalties add together.
  penalty_rasters <- list()

  # If age penalty applies to species
  if(spp %in% names(age_penalty_table)){
    penalty_rasters$age <- classify(
      x = age_raster,
      rcl = age_penalty_table[, c("forest_age_class_id", spp)]
    )
  }

  # If cover type penalty applies to species
  if(spp %in% names(type_penalty_table)){
    penalty_rasters$type <- classify(
      x = cover_type_raster,
      rcl = type_penalty_table[, c("cover_type_id", spp)]
    )
  }

  if(length(penalty_rasters) > 0){

    # Set NAs (non-forest pixels) to zero and sum the penalties
    penalty_raster <- sum(rast(lapply(penalty_rasters, subst, from = NA, to = 0)))

    # Convert resistance to ranks, add penalties, convert back to resistance
    res_model <- 2^(log2(res_model) + penalty_raster)

  }
  
  # Write to file
  writeRaster(
    x = res_model, 
    filename = file.path(output_dir, paste0("res_model_", spp, ".tif")),
    datatype = "INT4S",
    overwrite = TRUE)
  
}
