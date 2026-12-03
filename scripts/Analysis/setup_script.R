## ------------------------------- ##
## Script name: setup_script
##
## Purpose of script: Setup for workflow, including loading scripts, file locations etc.
##
## Author: Andrew Habrich
##
## Notes ------------------------- ##

## 1. Load relevant packages--------
# General utility
library(tidyverse)
library(dplyr)
library(rvest)
library(here)
library(patchwork)

# Spatial data manipulation
library(terra)
library(tidyterra)
library(sf)
library(sfheaders)
library(smoothr)
library(spatialEco)
library(gdistance)

## 2. File paths and directories --------
# Same project-root layout as Scripts/Preprocessing/0-constants.R, so the
# analysis reads the preprocessing outputs from where they are written.
data_dir <- here("Data")                          # raw inputs
spatial_dir <- here(data_dir, "Spatial")          # raw spatial data (PAs, SDMs, ...)
tabular_dir <- here(data_dir, "Tabular")          # tabular inputs (species list, lookup tables, species tables)
intermediate_dir <- here("Intermediate")
output_dir <- here("Output")                      # preprocessing outputs + numbered analysis outputs
fig_dir <- here(output_dir, "Figures")
table_dir <- here(output_dir, "Tables")

if (!dir.exists(intermediate_dir)) { dir.create(intermediate_dir) }
if (!dir.exists(output_dir)) { dir.create(output_dir) }

# Per-stage folders, each prefixed with the number of the script that writes
# it. Defined once here because later stages read them too -- the writing
# script creates its own folder(s).
sdm_cropped_dir <- here(intermediate_dir, "00_SDM_cropped")        # 00: SDMs cropped to the modelling extent
pa_pairs_dir    <- here(intermediate_dir, "01_PA_candidates")      # 01: {sp}_PApairs_dkernel_cutoff.csv / _edge_lines.gpkg
pa_patches_dir  <- here(output_dir, "01_PA_patches")               # 01: pa_patches.gpkg, pa_ctroidnodes.shp
stepping_stone_dir     <- here(intermediate_dir, "01b_stepping_stones") # 01b: {sp}_habitat.tif, {sp}_components.tif, pa_id_30m.tif (30 m)
stepping_stone_out_dir <- here(output_dir, "01b_stepping_stones")       # 01b: {sp}_pa_components.csv, {sp}_habitat_1km.tif
habitat_rules_dir      <- here(tabular_dir, "Stepping_stones")          # 01b inputs: what counts as habitat, per species (editable)
costdist_dir    <- here(intermediate_dir, "02_cost_distances")     # 02: {sp}_PA_costs.csv, {sp}_costdist_profiling.csv
mst_dir         <- here(intermediate_dir, "03_mst")                # 03: {sp}_mst_edges.csv, {sp}_mst.rds
mst_lines_dir   <- here(output_dir, "03_mst")                      # 03: {sp}_mst_lines.gpkg
corridor_dir    <- here(intermediate_dir, "04_lcp_corridors")      # 04: {sp}_lcp_corridors.gpkg
density_dir     <- here(intermediate_dir, "05_corridor_density")   # 05: {sp}_corridor_density.tif, all_species_corridor_density.tif
sdm_overlap_dir <- here(output_dir, "06_mst_SDM_overlap")          # 06: {sp}_habitat_overlap.tif
sensitivity_dir <- here(intermediate_dir, "07_sensitivity")        # 07: {sp}/{scenario}_result.csv, _mst_edges.csv, _overlap_1km.tif
sensitivity_out_dir <- here(output_dir, "07_sensitivity")          # 07: {sp}_mst_edge_retention.gpkg, {sp}_overlap_variability.tif
link_priority_int_dir <- here(intermediate_dir, "08_link_priority") # 08: region_land_1km.tif (reference-area mask)
link_priority_dir   <- here(output_dir, "08_link_priority")          # 08: {sp}_priority_links.gpkg, multispecies_priority_links.gpkg
stability_dir       <- here(output_dir, "09_priority_stability")     # 09: {sp}_priority_stability.gpkg
integration_dir     <- here(output_dir, "10_integration_sensitivity") # 10: {sp}_selection_frequency.tif, {sp}_integrated_classes.tif

# A species' resistance raster, written by Scripts/Preprocessing/6-resistance-raster.R
species_resistance_path <- function(sp) here(output_dir, paste0("res_model_", sp, ".tif"))

# A species' cropped SDM (00), named by the genus + species of its
# specieslist.xlsx sci_name (any subspecies epithet dropped). NA when there
# is no SDM for it -- SDMs aren't expected for every species.
species_sdm_path <- function(sci_name) {
  path <- here(sdm_cropped_dir, paste0(stringr::word(sci_name, 1, 2), ".tif"))
  if_else(file.exists(path), path, NA_character_)
}

## 3. Spatial ---------------------------
# CRS for Quebec
target_crs <- "EPSG:32198"

# Target resolution
target_res <- c(30, 30)

# Reference raster for grid
reference_ext <- ext(c(-830370, 429480, 117940, 744580)) # Quebec LULC
reference_raster <- rast(
  extent = reference_ext, 
  res = target_res, 
  crs = target_crs
) 

# Modelling extent
model_ext <- ext(c(
  -942562.735316926, 
  429467.232992499, 
  5971.82034726957, 
  744578.222380984
))

# Target extent
target_ext <- align(model_ext, reference_raster, snap = "near")

# Template raster
template_raster <- rast(
  extent = target_ext, 
  res = target_res, 
  crs = target_crs
) 

#---- negative exponential dispersal kernel helpers ----
# Shared by *PA candidate prefilter* and *MST edge cutoff*,
# so both use exactly the same kernel definition.
#
# p(d) = exp(-alpha * d); calibrated from a known (distance, probability)
# reference point via alpha = -log(p_ref) / d_ref. Same convention as
# graph4lg::kernel_param(mode = "A") if you want to cross-check.
dispersal_kernel_alpha <- function(p_ref, d_ref) {
    -log(p_ref) / d_ref
  }

dispersal_probability <- function(dist, alpha) {
  exp(-alpha * dist)
}

# sentinel value used to mark origin cells for terra::costDist() -- must not
# occur naturally in any resistance raster
sentinel_value <- -1

#---- species-specific corridor-density smoothing bandwidth (script 05) ----
# sigma = the MEAN of the species' negative-exponential dispersal kernel
# (median_dispersal / ln(2), since dispersal_kernel_alpha() is calibrated at
# p_ref = 0.5 i.e. the median) -- deliberately larger than the median
# dispersal distance itself, so the smoothed corridor surface reflects a
# species' broader potential-movement footprint, not just its single
# cheapest least-cost path. Species with dispersal_km > cap_km are treated
# as cap_km. Floored at 2 cells so
# near-sessile species still get a usable smoothing kernel.
#
# LITERATURE BASIS: this is not an arbitrary inflation of dispersal_km.
# Compton, B.W., McGarigal, K., Cushman, S.A., Gamble, L.R. (2007). "A
# Resistant-Kernel Model of Connectivity for Amphibians that Breed in
# Vernal Pools." Conservation Biology 21(3):788-799 -- the founding paper
# for resistant-kernel connectivity modeling (the same family of technique
# script 05 implements: kernel-smoothed density around dispersal paths,
# not a flat buffer) -- define their kernel's smoothing bandwidth h as the
# STANDARD DEVIATION of a curve fit to the species' actual dispersal-
# distance data (a normal curve there; h = 399.6 m for marbled
# salamanders). A separate, larger parameter -- the kernel's outer
# radius/truncation threshold -- is set to the species' MAXIMUM dispersal
# distance in the related UNICOR/resistant-kernel literature (Landguth et
# al.; Cushman et al.), not the bandwidth itself; that convention is what
# the cap_km treatment above separately mirrors.
# For THIS project's kernel family (negative exponential, not normal),
# mean = standard deviation = 1/alpha = median/ln(2) -- a basic property
# of the exponential distribution. So this formula computes exactly "1 SD
# of the fitted dispersal kernel," i.e. Compton et al.'s own definition of
# kernel bandwidth, just for a different parametric family. sigma
# exceeding the median dispersal distance is a mathematical consequence of
# SD > median for an exponential, not a separate inflation choice.
corridor_sigma <- function(dispersal_km, cap_km = 100,
                            min_sigma = 2 * res(template_raster)[1]) {
  d_m <- min(dispersal_km, cap_km) * 1000
  max(1 / dispersal_kernel_alpha(p_ref = 0.5, d_ref = d_m), min_sigma)
}

## 4. Shared pipeline parameters -----------
# Method settings used by more than one script (the stage scripts AND the
# sensitivity analysis, 07) -- defined once here so every script runs
# with the same values. Pure compute knobs (worker counts, batch sizes)
# stay in each script.

# Kernel probability defining the dispersal cutoff (01 prefilter, 03 MST
# edges): pairs are kept while p(d) >= this, i.e. out to a search radius
# of dispersal_km * log2(1 / kernel_p_threshold) (~4.3 x at 0.05).
kernel_p_threshold <- 0.05

# 01: upper limit on that search radius (edge-to-edge), whatever the
# kernel says. Far-dispersing species' kernel radii span most of the study
# area (ASFL 2485 km, LYCA 432 km at p = 0.05), and cost-distance (02) for
# pairs that far apart at 30 m is infeasible -- so their candidate pairs
# are every PA pair within this distance instead. Species whose radius is
# already shorter (AQCH 177 km and below) are unaffected. Keep it above the
# widest gap in the PA network (82 km) so capped species stay connected.
# At 200 km a capped species gets ~22,000 pairs and ~7e10 crop cells in 02,
# with most origins over cd_big_origin_cells.
max_search_radius_km <- 200

# 01b: habitat stepping stones (short dispersers). Within a habitat
# component, 01b keeps every direct pair (within the 01 search radius) plus
# each PA's `ss_k_nearest` nearest same-component PAs (edge-to-edge) and the
# component's Euclidean MST, so 02 doesn't cost every same-component pair.
# NULL keeps every same-component pair within max_search_radius_km.
ss_k_nearest <- 5

# 02: how far beyond an origin's candidate-destination bounding box to crop
# the resistance raster, as a fraction of that origin's farthest candidate
# distance (plus a minimum, so origins with few/close destinations still
# get a sane amount of room). Doubled once automatically if any
# destination comes back unreachable within the crop.
cd_buffer_frac <- 0.25
cd_buffer_min_m <- 1000

# 04: how far beyond each edge's straight-line bounding box to crop the
# resistance raster, as a fraction of that edge's straight-line distance
# (plus a minimum, so very short edges still get a sane amount of room).
# Doubled once automatically if the first attempt fails to find a path.
# Shrinking these is a free way to speed up tracing further, at some risk
# of more edges needing the doubled-buffer retry.
lcp_buffer_frac <- 0.25
lcp_buffer_min_m <- 1000
lcp_buffer_max_m <- 5000  # absolute cap regardless of edge length -- keeps very long edges' corridors from also being very wide
lcp_buffer_max_m_ss <- 20000  # the same cap for stepping-stone runs: their paths must stay in habitat chains tens of km long

# 05: how finely each species' own coarse grid resolves relative to its
# sigma (grid cell ~= sigma / cells_per_sigma): smaller = more detail
# retained, larger = faster/coarser. Cells are capped at common_res_m.
cells_per_sigma <- 10

# 05/07: common grid resolution (m) for combining/comparing surfaces
# across species or runs -- 1 km matches the SDMs' native resolution. Also
# the coarsest grid 05 smooths corridor density on (so 06 overlaps are <= 1 km).
common_res_m <- 1000

# 06: fraction of the corridor density raster's lowest values to treat as
# noise (set to NA before rescaling), e.g. 0.1 = drop the bottom 10%.
# Adapted from the worked example 06 was based on, not a validated
# threshold -- check whether it's dropping meaningful low-density
# corridor or genuinely negligible noise for your data before trusting it.
quantile_cutoff <- 0.1

# 08: link prioritization (see 08's header). A link is of high importance
# when it is in the top `priority_top_frac` of the species' MST links by
# its ProtConn contribution, or bridges two regional PA networks and is in
# the top `bridge_top_frac` (so bridges carrying almost no flow -- MAAM had
# some at ~1e-7 pp -- don't count; 1 = every bridge counts). The priority
# links in the top `core_top_frac` are the "Core" tier, the rest
# "Secondary": in 09's dispersal scenarios the top 10% stayed priority in
# 95-100% of runs, the 10-20% band and bridge-only links far less often.
# A link is habitat-supported when its longest stretch below the SDM cut-off is at
# most `gap_ratio_max` x the species' median dispersal distance (Beier et
# al. 2008). The SDM cut-off comes from `sdm_threshold_rule`: "mean" = the
# SDM's mean value over the region's land (Liu et al. 2005; the Eckert et
# al. SDMs come with no threshold), "median", or a number used as is. SDM
# values are sampled every `link_sample_spacing_m` along each LCP.
priority_top_frac <- 0.2
core_top_frac <- 0.1
bridge_top_frac <- 0.5
gap_ratio_max <- 1
sdm_threshold_rule <- "mean"
link_sample_spacing_m <- 100
louvain_seed <- 2026  # 08/09: fixes the (randomised) regional-network detection
# 08: critical links (critical_links()): `n_critical_flow` counts the fewest
# MST links that together hold this share of the species' summed ProtConn
# contributions (dprotconn_pp) -- how concentrated its connectivity is.
critical_flow_share <- 0.5
# 08: `n_cut_off_{x}pct` counts the MST links whose loss would cut off at
# least this share of all PAs from the rest (from edge betweenness). One
# summary column per value; the report's Table 2 shows 25% and 10%.
pa_cut_off_shares <- c(0.25, 0.10)

## 5. Per-species pipeline functions -----------
# The core of every stage (01-06, 08) as functions, shared with the
# sensitivity analysis -- see pipeline_functions.R.
source(file.path("Scripts", "Analysis", "pipeline_functions.R"))
