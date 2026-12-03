## ------------------------------- ##
## Script name: 00-SDM_preparation.R
## Purpose of script: Processes the SDMs from Eckert et al. for each species to fit the study extent.
#
#  The PA network needs no preparation here: script 01 reads it straight from
#  the preprocessing output (Output/pa_model_filter_500ha.shp).

## Author: Andrew Habrich
##
## Notes ------------------------- ##
suppressMessages(suppressWarnings(source(file.path("Scripts", "Analysis", "setup_script.R"))))

# SDMs ---------------------------------------------------------------------------
# Crop + reproject continent-wide SDMs to the modelling extent (one-time)
# SDMs in Data/Spatial/SDMs/ are continent-wide, 6-layer in their own CRS
# select just the "current" layer, crop (in the SDM's own CRS, cheap) to modelling_extent, then reproject

sdm_dir <- here(spatial_dir, "SDMs")
if (!dir.exists(sdm_cropped_dir)) dir.create(sdm_cropped_dir)

modelling_extent <- vect(here(output_dir, "modelling_extent.shp"))

sdm_files <- list.files(sdm_dir, pattern = "\\.tif$", full.names = TRUE)
for (sdm_file in sdm_files) {
  out_file <- file.path(sdm_cropped_dir, basename(sdm_file))
  if (file.exists(out_file)) {
    message("Already cropped: ", basename(sdm_file), " -- skipping.")
    next
  }
  message("Cropping/reprojecting SDM: ", basename(sdm_file))

  sdm <- rast(sdm_file)
  if (!"current" %in% names(sdm)) {
    warning(basename(sdm_file), ": no 'current' layer (layers: ",
            paste(names(sdm), collapse = ", "), ") -- skipping.")
    next
  }

  #This layer is the T0 SDM from Eckert et al. (not projected forward for climate scenarios)
  sdm <- sdm[["current"]]

  # fill NA gaps (e.g. reprojection edge cells, or areas the SDM has no
  # prediction for) with 0 -- treated as "no suitability" rather than left
  # undefined, so script 06's corridor x SDM multiplication doesn't punch
  # NA holes into the overlap where corridor density is otherwise valid.
  sdm[is.na(sdm)] <- 0

  # crop in the SDM's own CRS first (cheap), using modelling_extent
  # reprojected into that CRS and -- a rectangle in
  # one CRS doesn't map to a rectangle in another, so the buffer has to be
  # generous enough that the true corresponding region stays inside it --
  # then reproject the now-small piece onto the project's CRS.
  extent_in_sdm_crs <- project(modelling_extent, crs(sdm))
  sdm <- crop(sdm, ext(extent_in_sdm_crs) + 10000)
  sdm <- project(sdm, target_crs)

  writeRaster(sdm, out_file, overwrite = TRUE)
  message("  -> saved ", out_file)
}
