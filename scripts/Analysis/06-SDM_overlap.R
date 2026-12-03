## ------------------------------- ##
## Script name: 06-SDM_overlap
##
## Purpose of script: Overlay the kernel-smoothed corridor density surface
# (script 05) with an externally-produced species distribution model (SDM)
# raster, to get a species-specific connectivity map -- how well does the
# traced corridor network line up with independently-modeled suitable
# habitat? Only runs for species with an SDM raster available
# (species_sdm_path() in setup_script.R matches each species' scientific
# name in specieslist.xlsx against the SDMs cropped by script 00 -- species
# without a match there are skipped, since SDMs aren't expected for every
# species).
#
# Adapted from a worked example script (Suitable_habitat_overlap.R):
#   1. drop the bottom `quantile_cutoff` of corridor density values as
#      noise (set to NA), then rescale the remainder to [0, 1]
#   2. reproject/crop/mask the SDM raster onto the corridor raster's grid
#   3. multiply corridor x SDM suitability, rescale the product to [0, 1]
#
## Author: Andrew Habrich
##
## Notes ------------------------- ##
# SCALE: the original design (from the worked example this was adapted
# from) started by extend()-ing the corridor raster out to the FULL study
# area, filling the new cells with the corridor raster's own minimum. At
# this project's scale that reintroduces the exact full-modelling-extent
# cost scripts 02/04/05 already had to be fixed for --
# {species}_corridor_density.tif is already cropped to that species' own
# corridor network (script 05's per-edge design), and blowing it back up
# to province scale just to pad mostly-empty space with a near-constant
# background value isn't worth the cost, especially since nothing
# downstream of this script needs a full-extent raster. So this version
# skips extend()/NA-fill entirely and works on the already-cropped extent
# throughout. The "how does this sit in the bigger picture" visual context
# isn't lost: the QA PNG still draws the full study area boundary as a
# vector layer, and ggplot's default panel extent expands to fit every
# layer -- so the saved PNG shows the small raster patch positioned within
# the full study area outline regardless of the raster's own extent. Only
# the raster DATA stays small; the figure's context doesn't change.
# ============================================================
suppressMessages(suppressWarnings(source(file.path("Scripts", "Analysis", "setup_script.R"))))
# library(ggplot2)
# library(tidyterra)
# library(ggnewscale)

## ---- Sample test: restrict to a couple of example species ----
## Set to NULL to run the full species list; set to a vector of species
## codes to test/compare just those species instead.
#species_subset <- c("ASFL")  # e.g. NULL for all species
species_subset <- c("MAAM", "ASFL", "DOOR", "DRPI", "AQCH")  # e.g. NULL for all species
overwrite <- TRUE  # set TRUE to force recomputation of species already done

## quantile_cutoff (fraction of the lowest corridor density values dropped
## as noise) is set in setup_script.R; the overlay itself is sdm_overlap()
## in pipeline_functions.R.

## reads script 05's density_dir, writes sdm_overlap_dir (both set in setup_script.R)
if (!dir.exists(sdm_overlap_dir)) dir.create(sdm_overlap_dir)

specieslist <- readxl::read_excel(here(tabular_dir, "specieslist.xlsx"))
if (!is.null(species_subset)) {
  specieslist <- specieslist %>% filter(species %in% species_subset)
}
## Networks to run (species_runs()): "pa" = PA-only, "ss" = habitat stepping stones
networks <- c("pa", "ss")
runs <- species_runs(specieslist, networks)

# Load the study extent and PA nodes for the loop
study_area <- vect(here(output_dir, "study_area.shp"))
nodes_v <- vect(here(pa_patches_dir, "pa_ctroidnodes.shp"))

# Loop over each species to get the overlap with the LC corridor and the SDM model
for (r in seq_len(nrow(runs))) {
  sp <- runs$run[r]     # the run: species code, or {species}_ss (stepping stones)
  i <- runs$row[r]     # its species' row of specieslist
  out_path <- file.path(sdm_overlap_dir, paste0(sp, "_habitat_overlap.tif"))

  if (file.exists(out_path) && !overwrite) {
    message(sp, ": ", out_path, " already exists -- skipping (set overwrite <- TRUE to redo).")
    next
  }

  sdm_path <- species_sdm_path(specieslist$sci_name[i])
  if (is.na(sdm_path) || !file.exists(sdm_path)) {
    message(sp, ": no SDM raster available -- skipping.")
    next
  }

  corridor_path <- file.path(density_dir, paste0(sp, "_corridor_density.tif"))
  if (!file.exists(corridor_path)) {
    warning(sp, ": missing ", corridor_path, " -- run script 05 first. Skipping.")
    next
  }

  message("Computing habitat overlap for: ", sp)
  corridor <- rast(corridor_path)

  # drop the bottom quantile_cutoff of corridor values as noise, rescale,
  # bring the SDM onto the corridor raster's (already small) grid, and
  # multiply corridor x SDM suitability (rescaled to [0, 1]) -- this
  # assumes connectivity is modulated by habitat suitability; see
  # sdm_overlap() to change how the two are combined
  overlap <- sdm_overlap(corridor, sdm_path, quantile_cutoff)

  writeRaster(overlap, out_path, overwrite = TRUE)
  message("  -> saved ", out_path)
}

# # quick QA figure -- full study area boundary + PA nodes for context,
# # even though the raster data itself only covers this species' corridor extent
# grad <- hypso.colors(n = 15, palette = "dem_screen")
# overlap <- rast(here(sdm_overlap_dir, "MAAM_habitat_overlap.tif"))
# pa_patches <- read_sf(here(pa_patches_dir, "pa_patches.gpkg"))
# water <- rast(here(output_dir, "water_raster.tif"))
# water <- ifel(water == 4, 1, NA)  # keep only QA class 4 (water), everything else -> NA
# names(water) <- "water_mask"
# 
# p <- ggplot() +
#   geom_spatraster(data = water, aes(fill = water_mask), maxcell = 500000, na.rm = TRUE) +
#   scale_fill_gradient(low = "lightblue", high = "lightblue", na.value = NA, guide = "none") +
#   ggnewscale::new_scale_fill() +
#   geom_spatraster(data = overlap, maxcell = 500000) +
#   geom_spatvector(data = study_area, fill = NA, color = "gray20", linewidth = 0.8) +
#   geom_spatvector(data = pa_patches, fill = "violet", color = "gray50", linewidth = 0.3) +
#   #geom_spatvector(data = nodes_v, fill = "lightblue", colour = "grey20", alpha = 0.3) +
#   scale_x_continuous(expand = c(0, 0)) +
#   scale_y_continuous(expand = c(0, 0)) +
#   scale_fill_gradientn(colours = grad, na.value = NA, name = "Couverture du corridor") +
#   theme_bw()
# plot(p)
# 
# #save to file
# png_path <- file.path(fig_dir, paste0(sp, "_habitat_overlap.png"))
# ggsave(plot = p, width = 10, height = 8, filename = png_path)
# message("  -> saved ", png_path)