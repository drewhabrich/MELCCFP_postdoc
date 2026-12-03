## ------------------------------- ##
## Script name: pipeline_functions
##
## Purpose of script: The per-species core of every pipeline stage
##   (01, 01b, 02-06, 08) as plain functions, shared by the
##   stage scripts AND the sensitivity analysis (07) -- so a sensitivity
##   run executes exactly the production code, with only its input
##   parameters changed. Sourced at the end of setup_script.R; never source
##   it on its own (it relies on the packages, template_raster, kernel
##   helpers and shared parameters defined there).
##
## Author: Andrew Habrich
##
## Notes ------------------------- ##
# PARALLEL WORKERS: several functions below run ON PSOCK workers
# (compute_chunk_dist, crop_extent_for_origin, cost_distance_for_origin,
# attempt_edge_lcp, trace_edge_lcp, lcp_worker, edge_density_worker). They
# are deliberately defined at top level (global environment): they
# reference per-species objects (pa_sf, candidate_pairs, resistance_path,
# mst_edges, edge_coords_list, ...) as FREE variables, which clusterExport()
# places in each worker's global environment. Don't nest them inside
# another function -- their enclosing environment would then be serialized
# with them and the free-variable lookup would stop reaching the exported
# copies. The orchestrating functions (find_candidate_pairs(),
# compute_cost_distances(), trace_lcp_corridors(), corridor_density())
# export their per-species objects with clusterExport(..., envir =
# environment()) for the same reason.
# ============================================================

## 1. Dispersal kernel + candidate PA pairs (01) ###############################

## A species' negative-exponential kernel: dispersal_km is the median
## (p_ref = 0.5) dispersal distance; search_radius is where the kernel
## drops to p_threshold (= dispersal_km * log2(1 / p_threshold)), capped at
## max_search_radius_km (setup_script.R) for far-dispersing species.
species_kernel <- function(dispersal_km, p_threshold = kernel_p_threshold) {
  alpha <- dispersal_kernel_alpha(d_ref = dispersal_km * 1000, p_ref = 0.5)
  list(alpha = alpha, p_threshold = p_threshold,
       search_radius = min(-log(p_threshold) / alpha, max_search_radius_km * 1000))
}

## Worker: exact edge-to-edge distance for one chunk of pairs. `pa_sf` is a
## free variable -- clusterExport() it to the cluster first.
compute_chunk_dist <- function(rows) {
  units::drop_units(
    st_distance(pa_sf[rows$from_idx, ], pa_sf[rows$to_idx, ], by_element = TRUE)
  )
}

## Candidate PA pairs within `kernel$search_radius`, edge-to-edge: sparse
## neighbour list from st_is_within_distance() (spatial index -- fast),
## then exact st_distance() for just those pairs, spread over `cl` (which
## must already have `pa_sf` exported). Returns a
## tibble(from, to, euclidean_dist, euclidean_kernel_prob), or NULL if no
## pair is within range.
find_candidate_pairs <- function(pa_sf, site_ids, kernel, cl, n_workers, sp = "") {
  search_radius <- kernel$search_radius

  ## NOTE: this prefilter only helps as much as the search radius actually
  ## excludes -- a species at the max_search_radius_km cap still gets tens
  ## of thousands of pairs, in which case the exact-distance step below is
  ## genuinely a lot of work, not a hang.
  nbrs <- st_is_within_distance(pa_sf, dist = search_radius, sparse = TRUE)
  pairs <- bind_rows(lapply(seq_along(nbrs), function(idx) {
    js <- nbrs[[idx]][nbrs[[idx]] > idx]  # from < to only -- drop self-matches and duplicate pairs
    if (length(js) == 0) return(NULL)
    tibble(from_idx = idx, to_idx = js)
  }))

  if (nrow(pairs) == 0) return(NULL)

  n_pairs <- nrow(pairs)
  message("  ", sp, ": ", n_pairs, " candidate pair(s) after spatial-index ",
          "prefilter -- computing exact distances...")

  ## Split into chunks and dispatch them across the cluster (load-balanced),
  ## in batches so progress can still be reported as batches complete --
  ## more chunks than workers (n_workers * 4) keeps workers busy even when
  ## chunks finish at uneven speeds.
  n_chunks <- min(n_pairs, max(20, n_workers * 4))
  chunk_size <- ceiling(n_pairs / n_chunks)
  chunk_ids <- ceiling(seq_len(n_pairs) / chunk_size)
  ## row_id tracks each pair's true position in `pairs` explicitly --
  ## tibbles (unlike base data.frame) reset rownames() to a fresh 1:n on
  ## every subset, so split()'s chunks can't be re-placed into exact_dist
  ## via rownames() (that silently scrambled/zeroed results before).
  pairs$row_id <- seq_len(n_pairs)
  chunks <- split(pairs, chunk_ids)

  exact_dist <- numeric(n_pairs)
  dispatch_batches <- split(seq_along(chunks), ceiling(seq_along(chunks) / (n_workers * 2)))
  n_done <- 0
  for (b in dispatch_batches) {
    batch_out <- parallel::parLapplyLB(cl, chunks[b], compute_chunk_dist)
    exact_dist[unlist(lapply(chunks[b], function(x) x$row_id))] <- unlist(batch_out)
    n_done <- n_done + sum(vapply(chunks[b], nrow, integer(1)))
    message("  ", sp, ": ", n_done, "/", n_pairs, " pair(s) processed")
  }

  candidates <- tibble(
    from = site_ids[pairs$from_idx],
    to   = site_ids[pairs$to_idx],
    euclidean_dist = exact_dist
  ) %>%
    filter(euclidean_dist <= search_radius) %>%  # defensive: guards any index/exact boundary mismatch
    mutate(euclidean_kernel_prob = dispersal_probability(euclidean_dist, kernel$alpha))

  candidates
}

## 1b. Habitat stepping stones (01b) ##########################################

## The editable habitat rules in habitat_rules_dir (setup_script.R): three
## class tables with one 1/0 column per species -- LULC class, forest age
## class, forest cover type -- and habitat_params.csv, one row per species.
read_habitat_rules <- function(dir = habitat_rules_dir) {
  list(
    lulc   = read.csv(file.path(dir, "lulc_habitat.csv")),
    age    = read.csv(file.path(dir, "age_habitat.csv")),
    cover  = read.csv(file.path(dir, "cover_type_habitat.csv")),
    params = read.csv(file.path(dir, "habitat_params.csv"), na.strings = c("", "NA"))
  )
}

## One species' 1/0 column of a class table, as a lookup (ids -> ok). Stops
## when the species has no column or a blank in it, so a half-filled table
## can't silently turn classes into non-habitat.
habitat_lookup <- function(tbl, sp) {
  if (!sp %in% names(tbl)) stop("habitat rules: no ", sp, " column in a class table")
  if (anyNA(tbl[[sp]])) stop("habitat rules: blank values in the ", sp, " column of a class table")
  list(ids = tbl[[1]], ok = as.integer(tbl[[sp]] != 0))
}

## terra::lapp() worker for habitat_mask(): habitat when the LULC class is 1 and,
## on cells where the age / cover-type rasters have a value (forest pixels),
## the age class and cover type are 1 too -- the same "forest pixels only"
## rule as the age/cover penalties in Preprocessing/6-resistance-raster.R.
## Classes missing from a table count as 0.
habitat_cells <- function(lulc, age, cover, lulc_lk, age_lk, cover_lk) {
  h <- lulc_lk$ok[match(lulc, lulc_lk$ids)]
  h[is.na(h)] <- 0L
  a <- age_lk$ok[match(age, age_lk$ids)]
  h[!is.na(age) & (is.na(a) | a == 0L)] <- 0L
  cv <- cover_lk$ok[match(cover, cover_lk$ids)]
  h[!is.na(cover) & (is.na(cv) | cv == 0L)] <- 0L
  h[is.na(lulc)] <- NA
  h
}

## Grows a 1/0 raster by `radius_m`: a cell becomes 1 when a 1-cell's centre
## lies within radius_m of its own (circular focal max). Radii under one cell
## leave it unchanged.
dilate_mask <- function(x, radius_m, ...) {
  k_m <- floor(radius_m / res(x)[1]) * res(x)[1]
  if (k_m < res(x)[1]) return(x)
  w <- (focalMat(x, k_m, type = "circle") > 0) * 1
  terra::focal(x, w = w, fun = "max", na.rm = TRUE, ...)
}

## A species' 1/0 habitat raster on the LULC grid (NA where the LULC is NA).
## `p` is the species' row of habitat_params.csv:
##   habitat_raster -- path to a ready-made habitat raster (non-zero =
##                     habitat); when set it replaces the class tables
##   use_sdm        -- also require SDM >= `sdm_threshold` (the 1 km SDM,
##                     resampled to the grid)
##   water_buffer_m -- also require LULC water (class 4) within this many m
## then habitat clumps (8-connected) under `min_patch_cells` are dropped.
habitat_mask <- function(sp, rules, p, lulc, age, cover, sdm = NULL,
                         sdm_threshold = NA_real_, min_patch_cells = 1, filename = "") {
  if (!is.na(p$habitat_raster)) {
    h <- rast(p$habitat_raster)
    h <- if (same.crs(h, lulc)) terra::resample(h, lulc, method = "near") else project(h, lulc, method = "near")
    hab <- terra::mask(ifel(!is.na(h) & h != 0, 1, 0), lulc)
  } else {
    hab <- terra::lapp(c(lulc, age, cover), fun = habitat_cells,
                lulc_lk = habitat_lookup(rules$lulc, sp),
                age_lk = habitat_lookup(rules$age, sp),
                cover_lk = habitat_lookup(rules$cover, sp))
  }
  if (isTRUE(as.logical(p$use_sdm))) {
    if (is.null(sdm) || is.na(sdm_threshold)) stop(sp, ": use_sdm is TRUE but there is no SDM / cut-off")
    sdm_ok <- terra::resample(sdm >= sdm_threshold, lulc, method = "near")
    hab <- ifel(!is.na(sdm_ok) & sdm_ok == 1, hab, 0)
  }
  if (!is.na(p$water_buffer_m)) {
    near_water <- dilate_mask(ifel(lulc == 4, 1, 0), p$water_buffer_m)
    hab <- hab * near_water
  }
  if (min_patch_cells > 1) {
    ## terra::sieve() also fills small non-habitat holes; multiplying by the
    ## unsieved mask puts those back, so it only removes small habitat clumps
    hab <- hab * terra::sieve(hab, threshold = min_patch_cells, directions = 8)
  }
  terra::mask(hab, lulc, filename = filename, overwrite = TRUE,
       datatype = "INT1U", gdal = "COMPRESS=DEFLATE")
}

## Habitat stepping-stone components. PA cells (`pa_r`, site_id per cell) are
## added to the habitat mask -- PAs are the network's nodes whatever their
## land cover -- the mask is grown by half of `gap_m`, and the 8-connected
## patches of the result are labelled. Habitat/PA cells share a component
## when a chain of habitat links them with no gap wider than about gap_m:
## script 01's search radius applied cell to cell. The growth radius is
## rounded to whole cells, so 01b also merges the components of every
## direct (01) pair explicitly (merge_labels()). Returns list(components =
## the label raster, NA outside the grown mask; gap_m = the gap the growth
## actually bridges, 2 x the growth radius in whole cells).
stepping_stone_components <- function(habitat, pa_r, gap_m, filename = "") {
  grow_m <- round(gap_m / 2 / res(habitat)[1]) * res(habitat)[1]
  nodes <- ifel(!is.na(pa_r), 1, habitat)
  grown <- dilate_mask(nodes, grow_m)
  comp <- terra::patches(grown, directions = 8, zeroAsNA = TRUE, filename = filename, overwrite = TRUE,
                  datatype = "INT4U", gdal = "COMPRESS=DEFLATE")
  list(components = comp, gap_m = 2 * grow_m)
}

## Merges component labels that `label_pairs` (two columns of labels) link:
## each label becomes the smallest raster label in its merged group, so the
## result still points at a component in the label raster.
merge_labels <- function(labels, label_pairs) {
  label_pairs <- label_pairs[complete.cases(label_pairs), , drop = FALSE]
  label_pairs <- label_pairs[label_pairs[[1]] != label_pairs[[2]], , drop = FALSE]
  if (nrow(label_pairs) == 0) return(labels)
  g <- igraph::graph_from_data_frame(
    data.frame(from = as.character(label_pairs[[1]]), to = as.character(label_pairs[[2]])),
    directed = FALSE, vertices = data.frame(name = as.character(unique(c(labels, unlist(label_pairs))))))
  grp <- igraph::components(g)$membership[as.character(labels)]
  as.integer(ave(labels, grp, FUN = min))
}

## Each PA's component (tibble site_id, component). A PA whose own cells fall
## in two components (a narrow neck wider than the growth) links them, so
## those components are merged and a warning names the PA.
pa_components <- function(components, pa_r) {
  z <- terra::zonal(components, pa_r, fun = "min", na.rm = TRUE) |> setNames(c("site_id", "cmin")) |>
    left_join(terra::zonal(components, pa_r, fun = "max", na.rm = TRUE) |> setNames(c("site_id", "cmax")),
              by = "site_id")
  split_pa <- z$site_id[z$cmin != z$cmax]
  if (length(split_pa) > 0) {
    warning("PA(s) ", paste(split_pa, collapse = ", "), " span two habitat components -- merged through the PA.")
  }
  tibble(site_id = z$site_id, component = merge_labels(as.integer(z$cmin), z[, c("cmin", "cmax")]))
}

## Candidate pairs for 02 within each component, without costing every
## same-component pair: every direct pair (link_type "direct"), each PA's
## `k` nearest same-component PAs, and the component's Euclidean (edge-to-
## edge) MST so every component stays connected. k = NULL keeps every pair.
thin_stepping_stone_pairs <- function(pairs, k = ss_k_nearest) {
  if (is.null(k) || nrow(pairs) == 0) return(pairs)
  pairs$pair_row <- seq_len(nrow(pairs))
  ends <- bind_rows(pairs |> transmute(node = from, pair_row, euclidean_dist),
                    pairs |> transmute(node = to, pair_row, euclidean_dist))
  knn_rows <- ends |> group_by(node) |> slice_min(euclidean_dist, n = k, with_ties = FALSE) |> pull(pair_row)
  g <- igraph::graph_from_data_frame(
    pairs |> transmute(from = as.character(from), to = as.character(to), weight = euclidean_dist, pair_row),
    directed = FALSE)
  mst_rows <- igraph::E(igraph::mst(g))$pair_row
  pairs |> filter(link_type == "direct" | pair_row %in% c(knn_rows, mst_rows)) |> dplyr::select(-pair_row)
}

## Runs of the pipeline (02-06, 08): one row per species and network.
##   network "pa" -- the standard PA-only network (01), every species
##   network "ss" -- habitat stepping stones (01b), species with a row in
##                   habitat_params.csv
## `run` names the run's files: the species code for "pa" (file names as
## before), {species}_ss for "ss". `row` indexes `specieslist`, for the
## species' own attributes (dispersal, SDM, resistance).
species_runs <- function(specieslist, networks = c("pa", "ss")) {
  ss_species <- read.csv(file.path(habitat_rules_dir, "habitat_params.csv"))$species
  runs <- tibble(species = character(), network = character())
  if ("pa" %in% networks) runs <- bind_rows(runs, tibble(species = specieslist$species, network = "pa"))
  if ("ss" %in% networks) runs <- bind_rows(runs, tibble(species = intersect(specieslist$species, ss_species),
                                                        network = "ss"))
  runs |>
    mutate(run = if_else(network == "ss", paste0(species, "_ss"), species),
           row = match(species, specieslist$species)) |>
    arrange(row, network)
}

## Closes diagonal "leaks" in a gap raster (1 = gap, 0 = habitat/PA, NA =
## outside): terra::costDist() moves diagonally between two habitat cells
## for free even when the two cells beside that move are gap cells, so a
## road drawn as a diagonal staircase would cost nothing to cross. Each
## such habitat cell (gap to its south and west with habitat to its
## south-west, or gap to its south and east with habitat to its south-east)
## becomes a gap cell, so crossing costs one cell (30 m). One focal pass
## reads the five neighbours as bit flags.
close_diagonal_gaps <- function(gap) {
  w <- matrix(c(0, 0, 0,
                2, 0, 4,
                8, 1, 16), nrow = 3, byrow = TRUE)  # S = 1, W = 2, E = 4, SW = 8, SE = 16
  code <- terra::focal(gap, w = w, fun = "sum", na.rm = TRUE)
  codes <- 0:31
  leak <- (bitwAnd(codes, 1) > 0) &
    ((bitwAnd(codes, 2) > 0 & bitwAnd(codes, 8) == 0) | (bitwAnd(codes, 4) > 0 & bitwAnd(codes, 16) == 0))
  is_leak <- terra::classify(code, cbind(codes, as.integer(leak)))
  ifel(gap == 0 & is_leak == 1, 1, gap)
}

## The two rasters a stepping-stone ("ss") run of 02/04 works on, built from
## 01b's outputs in `dir` and cached there (rebuilt when older than their
## inputs):
##   gap_cost    0 on habitat and PA cells, 1 on gap cells (after
##               close_diagonal_gaps()), NA outside the species' habitat
##               components. Its cost-distance between two PAs is G, the
##               metres of gap crossed on the best route: link probability
##               exp(-alpha * G), with habitat and PAs free to cross.
##   resistance  the species' resistance raster, NA outside its components,
##               so cost-distances (02) and LCPs (04) stay in the habitat chain.
## The resistance raster is only written when `resistance_path` exists.
## Returns list(gap_cost = path, resistance = path).
stepping_stone_rasters <- function(sp, resistance_path = species_resistance_path(sp),
                                   dir = stepping_stone_dir, overwrite = FALSE) {
  comp_path <- file.path(dir, paste0(sp, "_components.tif"))
  hab_path  <- file.path(dir, paste0(sp, "_habitat.tif"))
  pa_path   <- file.path(dir, "pa_id_30m.tif")
  for (f in c(comp_path, hab_path, pa_path)) if (!file.exists(f)) stop(sp, ": missing ", f, " -- run 01b first")
  out <- list(gap_cost   = file.path(dir, paste0(sp, "_gap_cost.tif")),
              resistance = file.path(dir, paste0(sp, "_resistance_ss.tif")))
  stale <- function(f, inputs) overwrite || !file.exists(f) || file.mtime(f) < max(file.mtime(inputs))
  comp <- rast(comp_path)
  if (stale(out$gap_cost, c(comp_path, hab_path, pa_path))) {
    message("  ", sp, ": building the gap-cost raster...")
    gap <- ifel(rast(hab_path) == 1 | !is.na(rast(pa_path)), 0, 1)
    terra::mask(close_diagonal_gaps(gap), comp, filename = out$gap_cost, overwrite = TRUE,
                datatype = "INT1U", gdal = "COMPRESS=DEFLATE")
  }
  if (file.exists(resistance_path) && stale(out$resistance, c(comp_path, resistance_path))) {
    message("  ", sp, ": masking the resistance raster to the habitat components...")
    terra::mask(crop(rast(resistance_path), comp), comp, filename = out$resistance, overwrite = TRUE,
                datatype = "INT4S", gdal = "COMPRESS=DEFLATE")
  }
  out
}

## 2. Cost-distance (02) #######################################################

## terra decides how much of a raster to keep resident in memory (vs.
## spilling to disk) by querying the NODE's total physical RAM -- on a
## shared HPC node that can be hundreds of GB, far more than this job's
## actual --mem-per-cpu x --cpus-per-task cgroup allocation, so it can keep
## a huge crop fully resident right up until the cgroup OOM-kills the
## process. This reads the job's real allocation from SLURM's own env vars
## (NA outside a SLURM job, e.g. interactively -- terra's default
## node-RAM-based heuristic is then reasonable again).
slurm_job_mem_gb <- function() {
  mem_per_cpu_mb <- suppressWarnings(as.numeric(Sys.getenv("SLURM_MEM_PER_CPU", NA)))
  cpus_per_task  <- suppressWarnings(as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", NA)))
  if (is.na(mem_per_cpu_mb) || is.na(cpus_per_task)) NA_real_ else (mem_per_cpu_mb / 1024) * cpus_per_task
}

## Bounding-box extent of one origin plus all its candidate destinations,
## padded by a buffer sized as a fraction of the farthest destination.
## Shared by cost_distance_for_origin() (which crops the real raster to it)
## and estimate_origin_crop_cells() (which uses it, before any raster is
## touched, to route unusually wide-spread origins to the low-concurrency
## cluster).
crop_extent_for_origin <- function(origin_poly, dest_polys, dest_pairs, buffer_mult = 1) {
  buffer_dist <- max(max(dest_pairs$euclidean_dist) * cd_buffer_frac, cd_buffer_min_m) * buffer_mult
  ext(vect(rbind(origin_poly, dest_polys))) + buffer_dist
}

## Worker: cost-distance from one origin to all its candidate destinations,
## edge-to-edge (patch boundary to patch boundary): the whole origin
## polygon is marked as a zero-cost source region (terra::costDist()
## already supports multi-cell sources), and each destination's cost is
## the MINIMUM accumulated cost over its own polygon's cells -- i.e. the
## cost to whichever point on that patch's boundary is cheapest to reach,
## not to a single centroid. Both on a crop of the resistance raster sized
## to just this origin's search area. References `candidate_pairs` /
## `resistance_path` / `pa_patches` as free variables (exported by
## setup_costdist_cluster() / compute_cost_distances()). Returns
## list(data = <the pair-cost tibble>, timing = <per-step seconds for this
## origin, for profiling>) -- timing is split out from data so the
## diagnostic columns never leak into {sp}_PA_costs.csv. If a destination
## comes back unreachable within the crop, retries once with a doubled
## buffer before accepting the NA.
cost_distance_for_origin <- function(origin_id, buffer_mult = 1) {
  t0 <- Sys.time()
  origin_poly <- pa_patches[as.character(pa_patches$site_id) == as.character(origin_id), ]

  dest_pairs <- candidate_pairs  |>  filter(from == origin_id)
  dest_ids <- dest_pairs |> pull(to)
  # match(), not %in% filtering, to guarantee dest_polys is in the same
  # order as dest_ids -- extract()'s output order follows the polygon
  # input order, and it needs to line up with dest_ids below.
  dest_polys <- pa_patches[match(as.character(dest_ids), as.character(pa_patches$site_id)), ]

  crop_ext <- crop_extent_for_origin(origin_poly, dest_polys, dest_pairs, buffer_mult)
  t_setup <- Sys.time()

  friction <- crop(rast(resistance_path), crop_ext)
  t_crop <- Sys.time()

  origin_mask <- rasterize(vect(origin_poly), friction)
  friction <- ifel(!is.na(origin_mask), sentinel_value, friction)
  t_mask <- Sys.time()

  cost_surface <- costDist(friction, target = sentinel_value, scale = 1)
  t_costdist <- Sys.time()

  cost_vals <- terra::extract(cost_surface, vect(dest_polys), fun = "min", na.rm = TRUE)[[2]]
  t_extract <- Sys.time()

  terra::tmpFiles(remove = TRUE)
  t_cleanup <- Sys.time()

  timing <- tibble(
    origin_id    = origin_id,
    buffer_mult  = buffer_mult,
    n_dest       = length(dest_ids),
    n_cells      = ncell(friction),
    setup_sec    = as.numeric(difftime(t_setup, t0, units = "secs")),
    crop_sec     = as.numeric(difftime(t_crop, t_setup, units = "secs")),
    mask_sec     = as.numeric(difftime(t_mask, t_crop, units = "secs")),
    costdist_sec = as.numeric(difftime(t_costdist, t_mask, units = "secs")),
    extract_sec  = as.numeric(difftime(t_extract, t_costdist, units = "secs")),
    cleanup_sec  = as.numeric(difftime(t_cleanup, t_extract, units = "secs")),
    total_sec    = as.numeric(difftime(t_cleanup, t0, units = "secs"))
  )

  if (any(is.na(cost_vals)) && buffer_mult == 1) {
    retry <- cost_distance_for_origin(origin_id, buffer_mult = 2)
    retry$timing <- bind_rows(timing, retry$timing)
    return(retry)
  }

  list(
    data = tibble(from = origin_id, to = dest_ids,
                  euclidean_dist = dest_pairs$euclidean_dist,
                  euclidean_kernel_prob = dest_pairs$euclidean_kernel_prob,
                  cost_dist = cost_vals),
    timing = timing
  )
}

## Builds a fresh cost-distance cluster with everything that doesn't change
## across species already exported (needs `pa_patches` in the global
## environment). Each worker gets an explicit share of the job's real
## memory budget (see slurm_job_mem_gb()) instead of letting terra assume
## it has the whole node, and spills to the job's local scratch rather than
## a default tempdir that may be slower or shared. 80% leaves headroom for
## R/OS overhead so terra spills before the cgroup limit is actually hit.
## `memmax_gb` (optional) sets that per-worker cap explicitly instead --
## e.g. on a desktop, where one MAAM-sized crop can commit ~14 GB and a few
## concurrent workers overcommit RAM (07 uses this locally).
setup_costdist_cluster <- function(ncores, memmax_gb = NA_real_) {
  new_cl <- parallel::makeCluster(ncores)
  parallel::clusterEvalQ(new_cl, {
    library(terra); library(sf); library(dplyr); library(tibble)
  })
  job_mem_gb <- slurm_job_mem_gb()
  worker_memmax_gb <- if (!is.na(memmax_gb)) memmax_gb else if (is.na(job_mem_gb)) NA_real_ else (job_mem_gb * 0.8) / ncores
  slurm_tmpdir <- Sys.getenv("SLURM_TMPDIR", "")
  parallel::clusterCall(new_cl, function(memmax_gb, tmp) {
    if (!is.na(memmax_gb)) terra::terraOptions(memmax = memmax_gb)
    if (nzchar(tmp)) terra::terraOptions(tempdir = tmp)
  }, worker_memmax_gb, slurm_tmpdir)
  parallel::clusterExport(new_cl, varlist = c(
    "pa_patches", "sentinel_value", "cd_buffer_frac", "cd_buffer_min_m",
    "crop_extent_for_origin", "cost_distance_for_origin"
  ))
  new_cl
}

## Cheap estimate of one origin's crop size in cells -- same bbox + buffer
## logic as cost_distance_for_origin(), but pure geometry, no raster read.
estimate_origin_crop_cells <- function(origin_id, candidate_pairs, pa_patches, res_m) {
  origin_poly <- pa_patches[as.character(pa_patches$site_id) == as.character(origin_id), ]
  dest_pairs  <- candidate_pairs |> filter(from == origin_id)
  dest_polys  <- pa_patches[match(as.character(dest_pairs$to), as.character(pa_patches$site_id)), ]
  e <- as.vector(crop_extent_for_origin(origin_poly, dest_polys, dest_pairs))
  ((e["xmax"] - e["xmin"]) / res_m) * ((e["ymax"] - e["ymin"]) / res_m)
}

## Cost-distance for every candidate pair of one species. Origins whose
## estimated crop exceeds `big_origin_cells` go to the low-concurrency
## `cl_big` cluster, the rest to `cl` (see 02's header). Returns
## list(costs, timing, cl, cl_big) -- a cluster whose worker died is
## rebuilt, so the caller must keep the returned clusters.
compute_cost_distances <- function(candidate_pairs, resistance_path, cl, cl_big,
                                   n_cores, big_n_cores, batch_size, big_origin_cells, sp = "",
                                   memmax_gb = NA_real_) {
  cd_env <- environment()
  ## `candidate_pairs` / `resistance_path` change every species -- export to both clusters.
  parallel::clusterExport(cl, varlist = c("candidate_pairs", "resistance_path"), envir = cd_env)
  parallel::clusterExport(cl_big, varlist = c("candidate_pairs", "resistance_path"), envir = cd_env)

  origins <- unique(candidate_pairs$from)
  n_origins <- length(origins)

  ## Cheaply estimate each origin's crop size so wide-destination-spread
  ## origins can be routed to the low-concurrency cluster before any worker
  ## actually crops a huge raster.
  res_m <- terra::res(terra::rast(resistance_path))[1]
  origin_cells <- vapply(origins, estimate_origin_crop_cells, numeric(1),
                         candidate_pairs = candidate_pairs, pa_patches = pa_patches, res_m = res_m)
  ## Largest crops first, so the slowest origins start early instead of
  ## trailing at the end of a tier while other workers sit idle.
  size_order   <- order(origin_cells, decreasing = TRUE)
  origins      <- origins[size_order]
  origin_cells <- origin_cells[size_order]
  big_origins   <- origins[origin_cells > big_origin_cells]
  small_origins <- origins[origin_cells <= big_origin_cells]

  message("Computing cost-distances for: ", sp, " (", nrow(candidate_pairs), " candidate pairs, ",
          n_origins, " origin nodes: ", length(small_origins), " normal on ", n_cores, " worker(s), ",
          length(big_origins), " big-crop outlier(s) on ", big_n_cores, " worker(s))")

  results <- list()
  timing_results <- list()

  ## Runs one tier's origins through parLapplyLB() in batches on the given
  ## cluster, appending each batch's results/timing. If a worker dies
  ## mid-batch (e.g. an unusually large search area exhausted its
  ## memory), parLapplyLB() throws rather than returning a result --
  ## rebuild that tier's cluster and mark this batch's origins as failed
  ## rather than letting that abort the whole run. Returns the rebuilt
  ## cluster (unchanged if no failure occurred).
  run_tier <- function(tier_cl, tier_origins, tier_batch_size, tier_ncores, tier_label) {
    if (length(tier_origins) == 0) return(tier_cl)
    batches <- split(seq_along(tier_origins), ceiling(seq_along(tier_origins) / tier_batch_size))
    n_done <- 0
    for (b in batches) {
      batch_results <- tryCatch(
        parallel::parLapplyLB(tier_cl, tier_origins[b], cost_distance_for_origin),
        error = function(e) {
          warning("  ", sp, " (", tier_label, "): cluster worker failed on this batch (",
                  conditionMessage(e), ") -- rebuilding the cluster and marking these ",
                  length(b), " origin(s) as failed, then continuing.")
          ## The dead worker breaks parLapplyLB() for the whole batch, but
          ## the OTHER workers in this cluster are still alive -- stop it
          ## explicitly before replacing it, or those survivors leak as
          ## orphan processes that keep consuming memory on top of the
          ## new cluster, compounding with every subsequent failure.
          try(parallel::stopCluster(tier_cl), silent = TRUE)
          tier_cl <<- setup_costdist_cluster(tier_ncores, memmax_gb)
          parallel::clusterExport(tier_cl, varlist = c("candidate_pairs", "resistance_path"), envir = cd_env)
          vector("list", length(b))
        }
      )
      results       <<- c(results, lapply(batch_results, function(x) if (is.null(x)) NULL else x$data))
      timing_results <<- c(timing_results, lapply(batch_results, function(x) if (is.null(x)) NULL else x$timing))
      n_done <- n_done + length(b)
      message("  ", sp, " (", tier_label, "): ", n_done, "/", length(tier_origins), " origin(s) processed")
      ## Persistent PSOCK workers are reused across every batch in this
      ## tier -- terra's C-level allocations aren't reliably reclaimed by
      ## R's GC between calls, so a long tier can creep in memory even
      ## without any single origin being oversized. Force a GC on each
      ## surviving worker between batches as a cheap safety net.
      try(parallel::clusterEvalQ(tier_cl, invisible(gc())), silent = TRUE)
    }
    tier_cl
  }

  cl     <- run_tier(cl, small_origins, batch_size, n_cores, "normal")
  cl_big <- run_tier(cl_big, big_origins, big_n_cores, big_n_cores, "big-crop")

  results <- results[!vapply(results, is.null, logical(1))]
  timing_results <- timing_results[!vapply(timing_results, is.null, logical(1))]

  list(costs = bind_rows(results), timing = bind_rows(timing_results), cl = cl, cl_big = cl_big)
}

## 3. MST (03) #################################################################

## Per-edge distribution stats for comparing species (written to
## mst_edge_stats.csv; mst_summary.csv keeps the network-level totals).
## Edge cost and detour factor are strongly right-skewed (SD > mean), so
## describe them with median [q25, q75] and min-max; use mean with its 95% CI
## (t-interval -- matches a bootstrap CI to ~1% at n ~ 550) only to compare
## means between species. The CI treats the MST edges as a sample, but edges
## are spatially non-independent, so it's optimistic -- a guide, not a test.
describe_values <- function(x) {
  x <- x[!is.na(x)]
  n <- length(x)
  if (n == 0) {
    return(tibble(n = 0L, mean = NA_real_, sd = NA_real_, ci95_low = NA_real_,
                  ci95_high = NA_real_, median = NA_real_, q25 = NA_real_,
                  q75 = NA_real_, min = NA_real_, max = NA_real_))
  }
  ci_half <- if (n > 1) qt(0.975, df = n - 1) * sd(x) / sqrt(n) else NA_real_
  tibble(
    n         = n,
    mean      = mean(x),
    sd        = if (n > 1) sd(x) else NA_real_,
    ci95_low  = mean(x) - ci_half,
    ci95_high = mean(x) + ci_half,
    median    = median(x),
    q25       = quantile(x, 0.25, names = FALSE),
    q75       = quantile(x, 0.75, names = FALSE),
    min       = min(x),
    max       = max(x)
  )
}

## PA areas in km^2, named by site_id. Uses the stored `area` column (the
## true area, computed in 00 before the 30 m polygon simplification), not
## st_area() of the simplified geometry -- they differ by up to ~7 km^2 per PA.
pa_area_lookup <- function(pa_patches) {
  setNames(pa_patches$area / 1e6, as.character(pa_patches$site_id))
}

## Land-only PA areas in km^2, named by site_id: each PA's area minus the
## water cells inside it (lakes are ~8% of PA area). ProtConn's region area
## is land only, so its PA areas have to be too. `water` is NA on land.
pa_land_area_lookup <- function(pa_patches, water) {
  n_water <- terra::extract(water, terra::vect(pa_patches), fun = function(x) sum(!is.na(x)), ID = FALSE)[[1]]
  setNames(pmax(pa_patches$area / 1e6 - n_water * prod(res(water)) / 1e6, 0),
           as.character(pa_patches$site_id))
}

## Land area (km^2) of a region polygon: its area minus the water cells in
## it. `water` is NA on land and already masked to the region.
region_land_area <- function(region_sf, water) {
  (sum(as.numeric(st_area(region_sf))) - terra::global(water, "notNA")[[1]] * prod(res(water))) / 1e6
}

## Equivalent connected area of a PA graph (Saura et al. 2011):
## ECA = sqrt(sum_ij a_i a_j p*_ij), where p*_ij is the most probable route
## from i to j (the largest product of link probabilities over all paths; 0
## between components; the i = j terms are a_i^2). `g` needs a
## `dispersal_probability` edge attribute and vertex names that are site_ids
## in `pa_area_km2`.
graph_eca <- function(g, pa_area_km2) {
  a <- unname(pa_area_km2[igraph::V(g)$name])
  if (anyNA(a)) stop("graph_eca(): no PA area for some site_ids in the graph")
  link_p <- igraph::E(g)$dispersal_probability
  ## -log turns the product of probabilities along a path into a sum, so
  ## shortest-path distances give p*_ij = exp(-D_ij)
  D <- igraph::distances(g, weights = if (length(link_p) > 0) -log(link_p) else NA)
  sqrt(sum(outer(a, a) * exp(-D)))  # exp(-Inf) = 0 between components
}

## ProtConn (Saura et al. 2017) = 100 * ECA / region land area, from land-only
## PA areas (pa_land_area_lookup()). protconn_pct uses the full candidate graph,
## protconn_mst_pct the same formula on the MST -- see 03's header for how they
## differ. prot_pct, the % of the region protected, is the upper limit of both.
protconn_stats <- function(candidate_g, mst_g, pa_land_km2, region_land_km2) {
  tibble(
    region_land_area_km2 = region_land_km2,
    pa_land_area_km2     = sum(pa_land_km2),
    prot_pct             = 100 * sum(pa_land_km2) / region_land_km2,
    protconn_pct         = 100 * graph_eca(candidate_g, pa_land_km2) / region_land_km2,
    protconn_mst_pct     = 100 * graph_eca(mst_g, pa_land_km2) / region_land_km2
  )
}

## Protected area held by an MST's network (one-row tibble):
##   largest_component_area_* -- PA area in the biggest connected component
##     (and its share of all PA area); < 1 only when the MST is a forest
##   isolated_pa_area_km2 -- area of PAs with no MST edge at all
##   eca_* -- graph_eca() of the MST. On a tree there is exactly one path per
##     pair, so this is a lower bound on the candidate graph's ECA. Link
##     probability is the euclidean-distance kernel (same as link_prob), so
##     ECA responds to dispersal distance and PA sizes but barely to
##     resistance. Its floor (no links at all) is sqrt(sum a_i^2), ~0.20 of
##     total PA area for the 5 km^2 PA set -- read eca_frac against that,
##     not against 0.
## `pa_area_km2` comes from pa_area_lookup().
mst_area_stats <- function(mst_g, pa_area_km2) {
  eca <- graph_eca(mst_g, pa_area_km2)
  a <- unname(pa_area_km2[igraph::V(mst_g)$name])
  total_area <- sum(a)
  comp_area <- tapply(a, igraph::components(mst_g)$membership, sum)
  tibble(
    total_pa_area_km2           = total_area,
    largest_component_area_km2  = max(comp_area),
    largest_component_area_frac = max(comp_area) / total_area,
    isolated_pa_area_km2        = sum(a[igraph::degree(mst_g) == 0]),
    eca_km2                     = eca,
    eca_frac                    = eca / total_area
  )
}

## Re-apply the dispersal cutoff to the costed pairs, then build the MST
## (or minimum spanning FOREST if disconnected) with cost_dist as the edge
## weight (Prim's algorithm). `pair_costs` is a {sp}_PA_costs.csv table,
## `site_ids` every PA node, `pa_area_km2` their areas (pa_area_lookup()).
## Returns list(graph, mst, edges, summary, edge_stats) -- `summary` is this
## species' mst_summary.csv row and `edge_stats` its mst_edge_stats.csv rows.
## `prob_dist` names the column the link probability is computed from:
## euclidean_dist (default, the PA-only network) or gap_dist for a
## stepping-stone run (metres of gap crossed, habitat and PAs free; 02).
## `apply_cutoff` = FALSE keeps every pair whatever its probability -- for a
## stepping-stone run, 01b already kept only pairs whose every gap is
## within the kernel's search radius.
build_mst <- function(pair_costs, site_ids, alpha, p_threshold, sp = "", pa_area_km2,
                      prob_dist = "euclidean_dist", apply_cutoff = TRUE) {
  edges <- pair_costs %>%
    filter(!is.na(cost_dist), !is.na(.data[[prob_dist]])) %>%
    ## SHOULD WE USE THE CUTOFF FROM EUCL. DISTANCE? COST DIST DOESNT REALLY MAKE SENSE...CAN BE EITHER ONE
    mutate(dispersal_probability = dispersal_probability(.data[[prob_dist]], alpha)) %>%
    filter(!apply_cutoff | dispersal_probability >= p_threshold)

  g <- igraph::graph_from_data_frame(
    edges %>% dplyr::select(from, to, weight = cost_dist, euclidean_dist, dispersal_probability,
                            any_of(c("gap_dist", "link_type"))),
    directed = FALSE,
    vertices = site_ids
  )

  n_components <- igraph::components(g)$no
  if (n_components > 1) {
    message("  ", n_components, " disconnected components -- result is a ",
            "minimum spanning FOREST, not a single tree.")
  }

  ## Generate the MST using the graph of PA nodes and the weighted edges (of cost)
  # The minimum spanning tree will have the smallest sum of edge weights (lowest costs)
  mst_g <- igraph::mst(g, weights = igraph::E(g)$weight, algorithm = "prim")
  mst_edges <- igraph::as_data_frame(mst_g, what = "edges") %>% as_tibble()

  weakest_link_prob <- if (nrow(mst_edges) > 0) min(mst_edges$dispersal_probability) else NA_real_
  mean_link_prob <- if (nrow(mst_edges) > 0) mean(mst_edges$dispersal_probability) else NA_real_

  ## detour factor: how much farther the cheapest cost-path is than a
  ## straight line, per MST edge -- flags edges where resistance forces a
  ## long detour relative to geography alone. NA (not Inf) for edges whose
  ## patches already touch (euclidean_dist = 0), since the ratio is
  ## undefined there.
  detour_factor <- ifelse(mst_edges$euclidean_dist > 0,
                           mst_edges$weight / mst_edges$euclidean_dist, NA_real_)
  n_detour_valid <- sum(!is.na(detour_factor))
  mst_degree <- igraph::degree(mst_g)
  ## cost-weighted diameter: worst-case cumulative cost between the two
  ## most distant connected PAs (NA, not 0, when there are no MST edges).
  mst_diameter_cost <- if (nrow(mst_edges) > 0) igraph::diameter(mst_g, weights = igraph::E(mst_g)$weight) else NA_real_

  summary_row <- tibble(
    species                    = sp,
    kernel_p_threshold         = p_threshold,
    n_nodes                    = igraph::vcount(g),
    n_candidate_edges          = igraph::ecount(g),
    n_isolated_nodes           = sum(igraph::degree(g) == 0),  # nodes with no candidate pair within dispersal range
    n_mst_edges                = igraph::ecount(mst_g),
    n_components               = n_components,
    total_mst_cost             = sum(igraph::E(mst_g)$weight),
    mean_mst_edge_cost         = if (nrow(mst_edges) > 0) mean(mst_edges$weight) else NA_real_,
    median_mst_edge_cost       = if (nrow(mst_edges) > 0) median(mst_edges$weight) else NA_real_,
    max_mst_edge_cost          = if (nrow(mst_edges) > 0) max(mst_edges$weight) else NA_real_,
    total_mst_euclidean_dist_m = if (nrow(mst_edges) > 0) sum(mst_edges$euclidean_dist) else NA_real_,
    mean_detour_factor         = if (n_detour_valid > 0) mean(detour_factor, na.rm = TRUE) else NA_real_,
    max_detour_factor          = if (n_detour_valid > 0) max(detour_factor, na.rm = TRUE) else NA_real_,
    mst_diameter_cost          = mst_diameter_cost,
    max_node_degree            = if (length(mst_degree) > 0) max(mst_degree) else NA_real_,
    weakest_link_prob          = weakest_link_prob,  # lowest dispersal probability among the MST's own edges
    mean_link_prob             = mean_link_prob
  ) %>%
    bind_cols(mst_area_stats(mst_g, pa_area_km2))

  edge_stats <- bind_rows(
    describe_values(mst_edges$weight)                %>% mutate(metric = "edge_cost",           unit = "resistance x m"),
    describe_values(mst_edges$euclidean_dist)        %>% mutate(metric = "edge_euclidean_dist", unit = "m"),
    describe_values(detour_factor)                   %>% mutate(metric = "detour_factor",       unit = "cost / m"),
    describe_values(mst_edges$dispersal_probability) %>% mutate(metric = "link_prob",           unit = "probability"),
    if ("gap_dist" %in% names(mst_edges))
      describe_values(mst_edges$gap_dist)            %>% mutate(metric = "edge_gap_dist",       unit = "m")
  ) %>%
    mutate(species = sp) %>%
    relocate(species, metric, unit)

  list(graph = g, mst = mst_g, edges = mst_edges, summary = summary_row, edge_stats = edge_stats)
}

## build_mst() with the settings of a run's network (species_runs()): the
## PA-only network ("pa") takes link probabilities from euclidean_dist and
## applies the kernel cutoff; a stepping-stone run ("ss") takes them from
## gap_dist with no cutoff. 03 and 08 both build their graphs through this.
run_build_mst <- function(pair_costs, network, site_ids, alpha, p_threshold, sp = "", pa_area_km2) {
  if (network == "ss") {
    build_mst(pair_costs, site_ids, alpha, p_threshold, sp, pa_area_km2,
              prob_dist = "gap_dist", apply_cutoff = FALSE)
  } else {
    build_mst(pair_costs, site_ids, alpha, p_threshold, sp, pa_area_km2)
  }
}

## MST edges as boundary-to-boundary (edge-to-edge) STRAIGHT lines: each
## runs between the nearest points on the two patches' actual boundaries
## (sf::st_nearest_points(), same endpoint method as trace_edge_lcp()).
## Not the routed least-cost corridor -- that's 04's job.
mst_edge_lines <- function(mst_edges, pa_patches) {
  edge_lines <- Map(function(from_id, to_id) {
    origin_poly <- pa_patches[as.character(pa_patches$site_id) == as.character(from_id), ]
    dest_poly   <- pa_patches[as.character(pa_patches$site_id) == as.character(to_id), ]
    st_nearest_points(origin_poly, dest_poly)
  }, mst_edges$from, mst_edges$to)

  mst_lines <- mst_edges
  st_geometry(mst_lines) <- do.call(c, edge_lines)
  st_crs(mst_lines) <- st_crs(pa_patches)
  mst_lines
}

## 4. Least-cost-path corridors (04) ###########################################
## See 04's header for why the transition surface is built per edge on a
## buffered, corridor-masked crop, and for the resistance -> conductance
## convention.

## Attempt to trace one edge's LCP on a crop of the raster at `resistance_path`,
## buffered by `buffer_mult` x the edge's normal buffer. Returns NULL (never
## throws) if the crop, transition build, or path tracing fails -- safe to
## call from a parallel worker.
attempt_edge_lcp <- function(from_xy, to_xy, resistance_path, buffer_mult, buffer_max_m = lcp_buffer_max_m) {
  edge_dist <- sqrt(sum((from_xy - to_xy)^2))
  buffer_dist <- min(max(edge_dist * lcp_buffer_frac, lcp_buffer_min_m), buffer_max_m) * buffer_mult

  edge_ext <- ext(
    min(from_xy[, 1], to_xy[, 1]) - buffer_dist,
    max(from_xy[, 1], to_xy[, 1]) + buffer_dist,
    min(from_xy[, 2], to_xy[, 2]) - buffer_dist,
    max(from_xy[, 2], to_xy[, 2]) + buffer_dist
  )

  tryCatch({
    resistance <- rast(resistance_path)
    resistance_crop <- crop(resistance, edge_ext)

    ## Mask down to a corridor around the straight line between the two
    ## nodes, not the full rectangle -- transition() excludes NA cells from
    ## the graph it builds, so this keeps graph size proportional to edge
    ## length rather than edge length squared.
    edge_line <- vect(rbind(from_xy, to_xy), type = "lines", crs = crs(resistance))
    edge_corridor <- buffer(edge_line, width = buffer_dist)
    resistance_crop <- mask(resistance_crop, edge_corridor)

    resistance_crop_r <- raster::raster(resistance_crop)

    tr <- transition(resistance_crop_r, transitionFunction = function(x) 1 / mean(x), directions = 8)
    tr <- geoCorrection(tr, type = "c", multpl = FALSE)

    path <- gdistance::shortestPath(tr, from_xy, to_xy, output = "SpatialLines")
    path_sf <- st_as_sf(path)
    st_crs(path_sf) <- crs(resistance)

    list(path = path_sf, resistance_crop = resistance_crop)
  }, error = function(e) NULL)
}

## Trace one MST edge's LCP, retrying once with a doubled buffer on failure.
## Edge-to-edge (patch boundary to patch boundary): from_xy/to_xy are the
## geometrically nearest points between the two PA polygons' boundaries
## (sf::st_nearest_points()), not centroids. `pa_patches` is a free variable.
## `buffer_max_m` caps the crop buffer (lcp_buffer_max_m; stepping-stone
## runs use the wider lcp_buffer_max_m_ss, their links following habitat
## chains tens of km long).
trace_edge_lcp <- function(from_id, to_id, resistance_path, buffer_max_m = lcp_buffer_max_m) {
  origin_poly <- pa_patches[as.character(pa_patches$site_id) == from_id, ]
  dest_poly   <- pa_patches[as.character(pa_patches$site_id) == to_id, ]

  nearest_line <- sf::st_nearest_points(origin_poly, dest_poly)
  nearest_coords <- sf::st_coordinates(nearest_line)

  from_xy <- nearest_coords[1, c("X", "Y"), drop = FALSE]
  to_xy   <- nearest_coords[2, c("X", "Y"), drop = FALSE]

  result <- attempt_edge_lcp(from_xy, to_xy, resistance_path, buffer_mult = 1, buffer_max_m = buffer_max_m)
  if (is.null(result)) {
    result <- attempt_edge_lcp(from_xy, to_xy, resistance_path, buffer_mult = 2, buffer_max_m = buffer_max_m)
  }
  result
}

## Worker: one MST edge's full task -- trace it, then attach its edge
## metadata. References `mst_edges` / `resistance_path` / `buffer_max_m` as
## free variables (exported by trace_lcp_corridors()).
lcp_worker <- function(j) {
  from_id <- as.character(mst_edges$from[j])
  to_id   <- as.character(mst_edges$to[j])

  result <- trace_edge_lcp(from_id, to_id, resistance_path, buffer_max_m)
  if (is.null(result)) return(NULL)

  lcp_sf <- result$path
  lcp_sf$from <- from_id
  lcp_sf$to <- to_id
  lcp_sf$cost_dist <- mst_edges$weight[j]
  lcp_sf$dispersal_probability <- mst_edges$dispersal_probability[j]
  lcp_sf
}

## Builds a fresh LCP cluster with everything that doesn't change across
## species already exported (needs `pa_patches` in the global environment).
setup_lcp_cluster <- function(n_workers) {
  new_cl <- parallel::makeCluster(n_workers)
  parallel::clusterEvalQ(new_cl, {
    library(terra); library(sf); library(gdistance); library(raster)
  })
  parallel::clusterExport(new_cl, varlist = c(
    "pa_patches", "lcp_buffer_frac", "lcp_buffer_min_m", "lcp_buffer_max_m",
    "attempt_edge_lcp", "trace_edge_lcp", "lcp_worker"
  ))
  new_cl
}

## Trace the LCPs of MST edges `edge_ids` (rows of `mst_edges`, which needs
## from/to/weight/dispersal_probability) across `cl`, in batches with
## progress messages. If a worker dies mid-batch (e.g. an outlier-long edge
## exhausted its memory), parLapplyLB() throws rather than returning a
## result -- the cluster is rebuilt and that batch marked failed rather
## than aborting the run. Returns list(paths, cl): `paths` is one entry per
## row of mst_edges (NULL where failed or not in edge_ids); keep the
## returned cluster.
trace_lcp_corridors <- function(mst_edges, resistance_path, cl, n_workers,
                                edge_ids = seq_len(nrow(mst_edges)), batch_size = 100, sp = "",
                                buffer_max_m = lcp_buffer_max_m) {
  lcp_env <- environment()
  ## `mst_edges` / `resistance_path` / `buffer_max_m` change every run -- re-export.
  parallel::clusterExport(cl, varlist = c("mst_edges", "resistance_path", "buffer_max_m"), envir = lcp_env)

  n_edges <- nrow(mst_edges)
  edge_paths <- vector("list", n_edges)

  batches <- split(edge_ids, ceiling(seq_along(edge_ids) / batch_size))
  n_done <- n_edges - length(edge_ids)

  for (b in batches) {
    batch_results <- tryCatch(
      parallel::parLapplyLB(cl, b, lcp_worker),
      error = function(e) {
        warning("  ", sp, ": cluster worker failed on this batch (", conditionMessage(e),
                ") -- rebuilding the cluster and marking these ", length(b),
                " edge(s) as failed, then continuing.")
        cl <<- setup_lcp_cluster(n_workers)
        ## setup_lcp_cluster() only exports the species-invariant objects --
        ## this species' mst_edges/resistance_path need re-exporting to
        ## the new cluster too, or the next batch fails the same way.
        parallel::clusterExport(cl, varlist = c("mst_edges", "resistance_path", "buffer_max_m"), envir = lcp_env)
        vector("list", length(b))
      }
    )
    edge_paths[b] <- batch_results
    n_done <- n_done + length(b)
    message("  ", sp, ": ", n_done, "/", n_edges, " edge(s) traced")
  }

  list(paths = edge_paths, cl = cl)
}

## 5. Corridor density (05) ####################################################
## See 05's header for the SIGMA / SCALE / PARALLELIZATION design notes.

## Worker: one MST edge's density contribution -- rebuild its geometry and
## this species' coarse grid from plain (serializable) values, rasterize +
## smooth on a small crop around the edge, write the result to a temp .tif,
## and return the path (a SpatRaster can't be returned from a worker).
## References `edge_coords_list`, `sp_grid_ext_vec`, `sp_grid_res`,
## `crop_buffer_m`, `gauss_1d`, `cell_area_km2`, `template_crs_wkt` as free
## variables (exported by setup_density_cluster() / corridor_density()).
edge_density_worker <- function(e) {
  edge_v <- vect(edge_coords_list[[e]], type = "lines", crs = template_crs_wkt)
  grid_template <- rast(ext(sp_grid_ext_vec), resolution = sp_grid_res, crs = template_crs_wkt)

  crop_ext <- ext(edge_v) + crop_buffer_m
  grid_crop <- crop(grid_template, crop_ext)

  length_per_cell_km <- rasterizeGeom(edge_v, grid_crop, fun = "length", unit = "km")
  density_raw <- length_per_cell_km / cell_area_km2  # km corridor per km^2, unsmoothed

  ## Separable Gaussian smoothing: one pass along rows, one along columns.
  density_smoothed <- focal(density_raw, w = matrix(gauss_1d, nrow = 1), fun = "sum", na.rm = TRUE)
  density_smoothed <- focal(density_smoothed, w = matrix(gauss_1d, ncol = 1), fun = "sum", na.rm = TRUE)

  out_path <- tempfile(fileext = ".tif")
  writeRaster(density_smoothed, out_path, overwrite = TRUE)
  out_path
}

## Builds a fresh density cluster: workers get the species-invariant pieces
## (CRS, the worker function); everything that varies per species is
## exported by corridor_density().
setup_density_cluster <- function(n_workers) {
  template_crs_wkt <- crs(template_raster)
  new_cl <- parallel::makeCluster(n_workers)
  parallel::clusterExport(new_cl, varlist = c("template_crs_wkt", "edge_density_worker"),
                          envir = environment())
  parallel::clusterEvalQ(new_cl, library(terra))
  new_cl
}

## Kernel-smoothed corridor density for one species' traced LCPs
## (`corridors`, sf), written to `out_path`. Sigma = corridor_sigma(dispersal_km),
## on the species' own grid (~sigma / cells_per_sigma, snapped to a multiple
## of 30 m, but never coarser than common_res_m = the SDMs' 1 km, so the 06
## overlay keeps the SDM's detail). Each edge is rasterized + smoothed on its own crop in
## parallel, then combined with mosaic(fun = "sum") -- valid because
## Gaussian smoothing is linear. Returns list(path, cl): path is NULL if no
## edge could be rasterized; keep the returned cluster.
corridor_density <- function(corridors, dispersal_km, cl, n_workers, out_path,
                             batch_size = 50, sp = "") {
  dens_env <- environment()
  template_crs_wkt <- crs(template_raster)

  corridors_v <- vect(corridors)
  n_edges <- nrow(corridors_v)

  ## Plain coordinate matrices, one per edge -- what actually gets
  ## exported to the cluster (SpatVector itself can't be).
  edge_coords_list <- lapply(seq_len(n_edges), function(e) {
    terra::geom(corridors_v[e, ])[, c("x", "y")]
  })

  sigma <- corridor_sigma(dispersal_km)
  ## capped at common_res_m: a capped species' grid is then exactly the
  ## common 1 km grid (same extent/resolution as to_common_grid())
  sp_grid_res_val <- min(common_res_m, max(30, round(sigma / cells_per_sigma / 30) * 30))
  sp_grid_res <- c(sp_grid_res_val, sp_grid_res_val)
  sp_grid_ext_vec <- as.vector(ext(template_raster))
  crop_buffer_m <- 3 * sigma
  cell_area_km2 <- (sp_grid_res_val * sp_grid_res_val) / 1e6

  ## 1D Gaussian profile, for separable smoothing. Extracted from terra's own
  ## 2D matrix (its center row, renormalized to sum to 1) rather than
  ## re-derived by hand, so it reproduces exactly what the 2D kernel would
  ## have -- a separable Gaussian's 2D matrix is the outer product of this
  ## profile with itself.
  sp_grid_template <- rast(ext(sp_grid_ext_vec), resolution = sp_grid_res, crs = template_crs_wkt)
  gauss_2d <- focalMat(sp_grid_template, sigma, "Gauss")
  gauss_1d <- gauss_2d[(nrow(gauss_2d) + 1) / 2, ]
  gauss_1d <- gauss_1d / sum(gauss_1d)

  sp_export_vars <- c("edge_coords_list", "sp_grid_ext_vec", "sp_grid_res",
                      "crop_buffer_m", "gauss_1d", "cell_area_km2")
  parallel::clusterExport(cl, varlist = sp_export_vars, envir = dens_env)

  message("Computing corridor density for: ", sp, " (", n_edges, " edge(s), ", n_workers, " worker(s)) -- ",
          "dispersal_km = ", dispersal_km, ", sigma = ", round(sigma), " m, ",
          "grid res = ", sp_grid_res_val, " m, crop buffer = ", round(crop_buffer_m), " m")

  edge_tif_paths <- vector("list", n_edges)
  batches <- split(seq_len(n_edges), ceiling(seq_len(n_edges) / batch_size))
  n_done <- 0

  for (b in batches) {
    batch_results <- tryCatch(
      parallel::parLapplyLB(cl, b, edge_density_worker),
      error = function(e) {
        warning("  ", sp, ": cluster worker failed on this batch (", conditionMessage(e),
                ") -- rebuilding the cluster and marking these ", length(b),
                " edge(s) as failed, then continuing.")
        cl <<- setup_density_cluster(n_workers)
        parallel::clusterExport(cl, varlist = sp_export_vars, envir = dens_env)
        vector("list", length(b))
      }
    )
    edge_tif_paths[b] <- batch_results
    n_done <- n_done + length(b)
    message("  ", sp, ": ", n_done, "/", n_edges, " edge(s) processed")
  }

  n_failed <- sum(vapply(edge_tif_paths, is.null, logical(1)))
  edge_tif_paths <- edge_tif_paths[!vapply(edge_tif_paths, is.null, logical(1))]

  if (length(edge_tif_paths) == 0) {
    warning(sp, ": no edges could be rasterized -- nothing saved.")
    return(list(path = NULL, cl = cl, n_failed = n_failed))
  }

  edge_density_rasters <- lapply(edge_tif_paths, rast)
  density_smoothed <- mosaic(sprc(edge_density_rasters), fun = "sum")

  writeRaster(density_smoothed, out_path, overwrite = TRUE)
  unlink(unlist(edge_tif_paths))  # done reading these back -- clean up the temp per-edge rasters
  message("  -> saved ", out_path, " (", length(edge_density_rasters), " of ", n_edges, " edge(s) combined",
          if (n_failed > 0) paste0(", ", n_failed, " skipped") else "", ")")

  list(path = out_path, cl = cl, n_failed = n_failed)
}

## Resample a raster onto the shared `common_res_m` grid over the full
## modelling extent (1 km = the SDMs' native resolution) -- averaging when
## downsampling (raster finer than the grid), bilinear when upsampling.
## Used for the multi-species map (05) and for comparing sensitivity runs.
to_common_grid <- function(r, res_m = common_res_m) {
  common_grid <- rast(ext(template_raster), resolution = res_m, crs = crs(template_raster))
  resample_method <- if (xres(r) <= res_m) "average" else "bilinear"
  resample(r, common_grid, method = resample_method)
}

## 6. SDM overlap (06) ##########################################################

rescale_raster <- function(r) {
  mm <- minmax(r)
  (r - mm[1, 1]) / (mm[2, 1] - mm[1, 1])
}

## Overlay a corridor density raster with a (pre-cropped, script 00) SDM:
##   1. drop the bottom `quantile_cutoff` of corridor density values as
##      noise (set to NA), then rescale the remainder to [0, 1]
##   2. reproject/crop/mask the SDM onto the corridor raster's grid
##   3. multiply corridor x SDM suitability, rescale the product to [0, 1]
sdm_overlap <- function(corridor, sdm_path, quantile_cutoff) {
  thresh <- as.numeric(global(corridor, fun = quantile, probs = quantile_cutoff, na.rm = TRUE))
  corridor_q <- ifel(corridor <= thresh, NA, corridor)
  corridor_q <- rescale_raster(corridor_q)

  # bring the SDM onto the corridor raster's (already small) grid
  sdm <- rast(sdm_path)
  sdm <- project(sdm, corridor_q)
  sdm <- crop(sdm, corridor_q)
  sdm <- mask(sdm, corridor_q)

  ### Combine corridor and species suitability by multiplication
  ## This assumes that connectivity is modulated by habitat suitability.
  #-#-#-# NOTE THIS CAN BE CHANGED TO WHATEVER IS APPROPRIATE #-#-#-#
  overlap <- corridor_q * sdm #straight multiplication used currently
  rescale_raster(overlap)
}

## 7. Sensitivity analysis (07) #############################################

## Comparisons of a sensitivity scenario with production. All return
## similarities in [0, 1] (1 = identical), so 1 - value is the change.

## Undirected edge keys ("small-large" site_id pairs) for an MST edge table.
mst_edge_keys <- function(edges) {
  a <- as.numeric(edges$from); b <- as.numeric(edges$to)
  paste(pmin(a, b), pmax(a, b), sep = "-")
}

## Topology agreement between two MSTs over the same node set:
##   edge_jaccard -- |shared edges| / |union of edges|
##   ref_edge_retention -- share of `ref`'s edges also in `x`
##   degree_spearman / betweenness_spearman -- rank agreement of per-node
##     degree / betweenness (hub and stepping-stone stability); NA when a
##     vector is constant (e.g. no edges)
compare_msts <- function(x, ref, site_ids) {
  kx <- mst_edge_keys(x); kr <- mst_edge_keys(ref)
  n_union <- length(union(kx, kr))
  n_shared <- length(intersect(kx, kr))
  node_stats <- function(edges) {
    g <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE,
                                       vertices = data.frame(name = site_ids))
    list(degree = igraph::degree(g), betweenness = igraph::betweenness(g, weights = NA))
  }
  safe_spearman <- function(a, b) {
    if (sd(a) == 0 || sd(b) == 0) return(NA_real_)
    cor(a, b, method = "spearman")
  }
  sx <- node_stats(x); sr <- node_stats(ref)
  tibble(
    edge_jaccard         = if (n_union == 0) 1 else n_shared / n_union,
    ref_edge_retention   = if (length(kr) == 0) 1 else n_shared / length(kr),
    degree_spearman      = safe_spearman(sx$degree, sr$degree),
    betweenness_spearman = safe_spearman(sx$betweenness, sr$betweenness)
  )
}

## A run's LCP network prepared for compare_corridors(): the dissolved
## lines (so corridor stretches shared by several MST edges count once),
## their `buffer_m` tolerance zone, and total dissolved length. Built once
## per run -- the buffer is the expensive part, so it's built from lines
## simplified to buffer_m / 10 (LCPs have a vertex every 30 m cell; that
## detail is irrelevant to a zone buffer_m wide, and the simplified line
## stays within buffer_m / 10 of the original).
corridor_set <- function(lcp, buffer_m = 1000) {
  lines <- st_union(st_geometry(lcp))
  list(lines = lines, zone = st_buffer(st_simplify(lines, dTolerance = buffer_m / 10), buffer_m),
       length = sum(as.numeric(st_length(lines))))
}

## Corridor-location agreement (Beier et al. 2009-style): share of one LCP
## network's (dissolved) length lying within the buffer of the other's,
## averaged over both directions (symmetric). Takes corridor_set()s; NULL
## = a run with no corridors.
compare_corridors <- function(a, b) {
  if (is.null(a) || is.null(b)) {
    return(tibble(corridor_agreement = if (is.null(a) && is.null(b)) 1 else 0))
  }
  share_within <- function(x, y) sum(as.numeric(st_length(st_intersection(x$lines, y$zone)))) / x$length
  tibble(corridor_agreement = mean(c(share_within(a, b), share_within(b, a))))
}

## Agreement between two surfaces on the SAME grid (to_common_grid() output),
## NA treated as 0 (no corridor), over cells positive in either:
##   spearman -- cell-wise rank correlation (descriptive only: cells are
##               spatially autocorrelated, so no p-value)
##   schoener_d -- 1 - 0.5 * sum|p - q| with each surface normalized to sum 1
##               (Warren, Glor & Turelli 2008)
##   top_jaccard -- Jaccard overlap of each surface's top `top_frac` of
##               positive cells (hotspot stability)
compare_surfaces <- function(r_a, r_b, top_frac = 0.1) {
  if (!compareGeom(r_a, r_b, stopOnError = FALSE)) stop("compare_surfaces(): rasters must share one grid -- use to_common_grid() first.")
  a <- values(r_a, mat = FALSE); b <- values(r_b, mat = FALSE)
  a[is.na(a)] <- 0; b[is.na(b)] <- 0
  keep <- a > 0 | b > 0
  a <- a[keep]; b <- b[keep]
  if (length(a) == 0 || sum(a) == 0 || sum(b) == 0) {
    return(tibble(spearman = NA_real_, schoener_d = NA_real_, top_jaccard = NA_real_))
  }
  top_set <- function(v) {
    pos <- which(v > 0)
    pos[v[pos] >= quantile(v[pos], 1 - top_frac, names = FALSE)]
  }
  ta <- top_set(a); tb <- top_set(b)
  tibble(
    spearman    = if (sd(a) == 0 || sd(b) == 0) NA_real_ else cor(a, b, method = "spearman"),
    schoener_d  = 1 - 0.5 * sum(abs(a / sum(a) - b / sum(b))),
    top_jaccard = length(intersect(ta, tb)) / length(union(ta, tb))
  )
}

## 8. Link prioritization (08) #################################################
## See 08's header for the framework (importance x habitat support) and its
## literature basis.

## Network-level importance of each MST link, one row per MST edge (`key` =
## mst_edge_keys(), so from/to order doesn't matter):
##   betweenness -- PA pairs whose only MST route uses the link. On a tree
##     this is n1 x n2, the PAs on either side: structure only, no areas.
##   dprotconn_pp -- drop in the MST's ProtConn (percentage points of the
##     region's land) when the link is removed: the area- and probability-
##     weighted flow with no other MST route (the PC connector fraction;
##     Saura & Rubio 2010). deca_pct is the same drop as a % of the MST's ECA.
##   dprotconn_candidate_pp -- the same drop on the full candidate graph,
##     where other links can take over: ~0 = replaceable, > 0 = no
##     substitute (irreplaceability; Rubio et al. 2012). The slow part --
##     pass candidate_g = NULL to skip it (NA); classify_links() doesn't
##     use it.
link_importance <- function(mst_g, candidate_g, pa_land_km2, region_land_km2) {
  mst_edges <- igraph::as_data_frame(mst_g, what = "edges") %>% as_tibble()
  if (nrow(mst_edges) == 0) return(NULL)
  pp <- function(eca_drop) 100 * pmax(eca_drop, 0) / region_land_km2

  eca_mst <- graph_eca(mst_g, pa_land_km2)
  eca_mst_minus <- vapply(seq_len(igraph::ecount(mst_g)), function(e)
    graph_eca(igraph::delete_edges(mst_g, e), pa_land_km2), numeric(1))

  ## A candidate link carries best routes only if it is itself the best
  ## route between its own two PAs (sub-paths of best routes are best
  ## routes) -- otherwise removing it changes nothing, so skip the recompute.
  from <- as.character(mst_edges$from)
  to <- as.character(mst_edges$to)
  if (is.null(candidate_g)) {
    eca_cand <- eca_cand_minus <- NA_real_
  } else {
    eca_cand <- graph_eca(candidate_g, pa_land_km2)
    D <- igraph::distances(candidate_g, weights = -log(igraph::E(candidate_g)$dispersal_probability))
    on_best_route <- -log(mst_edges$dispersal_probability) <= D[cbind(from, to)] + 1e-9
    cand_ids <- igraph::get_edge_ids(candidate_g, data.frame(from, to), directed = FALSE, error = FALSE)
    eca_cand_minus <- rep(eca_cand, nrow(mst_edges))
    for (k in which(on_best_route & cand_ids > 0)) {
      eca_cand_minus[k] <- graph_eca(igraph::delete_edges(candidate_g, cand_ids[k]), pa_land_km2)
    }
  }

  tibble(
    key                    = mst_edge_keys(mst_edges),
    from                   = from,
    to                     = to,
    cost_dist              = mst_edges$weight,
    euclidean_dist         = mst_edges$euclidean_dist,
    dispersal_probability  = mst_edges$dispersal_probability,
    betweenness            = igraph::edge_betweenness(mst_g, directed = FALSE, weights = NA),
    dprotconn_pp           = pp(eca_mst - eca_mst_minus),
    deca_pct               = 100 * pmax(eca_mst - eca_mst_minus, 0) / eca_mst,
    dprotconn_candidate_pp = pp(eca_cand - eca_cand_minus)
  )
}

## Restoration gain of each MST link (stepping-stone runs, 08): the rise in
## the MST's ProtConn (percentage points of the region's land) if the
## link's gaps were restored -- its probability set to 1, as if its habitat
## chain were continuous. One graph_eca() per link, like link_importance().
link_restoration_gain <- function(mst_g, pa_land_km2, region_land_km2) {
  eca_mst <- graph_eca(mst_g, pa_land_km2)
  n_links <- igraph::ecount(mst_g)
  gain <- vapply(seq_len(n_links), function(e) {
    g <- mst_g
    igraph::E(g)$dispersal_probability[e] <- 1
    graph_eca(g, pa_land_km2) - eca_mst
  }, numeric(1))
  tibble(key = mst_edge_keys(igraph::as_data_frame(mst_g, what = "edges")),
         dprotconn_restore_pp = 100 * pmax(gain, 0) / region_land_km2)
}

## Regional PA networks (Barnett & Belote 2021): communities of the candidate
## graph -- PAs more strongly linked to each other than to the rest -- by
## Louvain modularity, links weighted by dispersal probability. Returns
## community ids named by site_id (an isolated PA is its own community).
## Louvain is randomised: `seed` fixes the result.
regional_networks <- function(candidate_g, seed = 1) {
  set.seed(seed)
  cl <- igraph::cluster_louvain(candidate_g, weights = igraph::E(candidate_g)$dispersal_probability)
  setNames(as.integer(igraph::membership(cl)), igraph::V(candidate_g)$name)
}

## Critical links of one MST, four ways -- one row per row of `links`
## (needs key, from, to, betweenness and dprotconn_pp from link_importance()):
##   pas_cut_off, share_cut_off -- PAs the link's loss would cut off from
##     the rest of its tree (the smaller side), and that as a share of all
##     PAs in the network (not of the link's own tree, which would make a
##     link in a separate 2-PA tree cut off 50%). On a tree, unweighted edge
##     betweenness = n1 x n2 with n1 + n2 = the tree's PAs, so the smaller
##     side follows from it. 08 counts links with share_cut_off >= each of
##     pa_cut_off_shares.
##   eb_community_from/_to, eb_critical -- edge-betweenness (Girvan-Newman) communities of the
##     MST (igraph::cluster_edge_betweenness; Barnett & Belote 2021's
##     regional networks); critical = the link joins two communities.
##     Unweighted: the MST's `weight` is cost distance, which modularity
##     would read as tie strength. On a tree, modularity splits the PAs into
##     about sqrt(n) communities (~22 for 492 PAs) whatever the species, so
##     this count reflects network size more than the species, and it uses
##     only the number of PAs on each side (no areas or probabilities).
##   no_alternative -- no other route between the link's two PAs in the
##     candidate graph (the link is a bridge of it): losing it splits the
##     species' network even with every candidate link available. Which
##     links are candidates depends on kernel_p_threshold.
##   dprotconn_cum_share, critical_flow -- with links ranked by dprotconn_pp,
##     the share of the summed dprotconn_pp held by this link and every
##     higher-ranked one; critical_flow = among the fewest links holding
##     `flow_share` of it (ties at the cut-off broken by table order).
critical_links <- function(links, mst_g, candidate_g, flow_share = critical_flow_share) {
  eb <- igraph::cluster_edge_betweenness(mst_g, weights = NA, directed = FALSE)
  eb <- setNames(as.integer(igraph::membership(eb)), igraph::V(mst_g)$name)
  cand_edges <- igraph::as_data_frame(candidate_g, what = "edges")
  bridge_keys <- mst_edge_keys(cand_edges[as.integer(igraph::bridges(candidate_g)), , drop = FALSE])

  ord <- order(links$dprotconn_pp, decreasing = TRUE)
  total <- sum(links$dprotconn_pp)
  cum_share <- rep(NA_real_, nrow(links))
  critical_flow <- rep(FALSE, nrow(links))
  if (total > 0) {
    cum_share[ord] <- cumsum(links$dprotconn_pp[ord]) / total
    n_flow <- which(cum_share[ord] >= flow_share - 1e-12)[1]
    critical_flow[ord[seq_len(n_flow)]] <- TRUE
  }

  comp <- igraph::components(mst_g)
  n_tree <- unname(comp$csize[comp$membership[as.character(links$from)]])
  pas_cut_off <- round((n_tree - sqrt(pmax(n_tree^2 - 4 * links$betweenness, 0))) / 2)

  tibble(pas_cut_off         = pas_cut_off,
         share_cut_off       = pas_cut_off / igraph::vcount(mst_g),
         eb_community_from   = unname(eb[as.character(links$from)]),
         eb_community_to     = unname(eb[as.character(links$to)]),
         eb_critical         = eb_community_from != eb_community_to,
         no_alternative      = links$key %in% bridge_keys,
         dprotconn_cum_share = cum_share,
         critical_flow       = critical_flow)
}

## 1/NA mask of the region's land -- the ProtConn region: the modelling
## extent minus water -- on a `res_m` grid, used as the reference area for
## the habitat statistics. A cell is land when its centre is (`water` is NA
## on land).
region_land_mask <- function(extent_v, water, res_m = common_res_m) {
  grid <- rast(ext(extent_v), resolution = res_m, crs = crs(water))
  in_region <- cells(rasterize(extent_v, grid))
  centres <- vect(xyFromCell(grid, in_region), crs = crs(water))
  is_water <- !is.na(terra::extract(water, centres, ID = FALSE)[[1]])
  mask <- init(grid, NA_real_)
  mask[in_region[!is_water]] <- 1
  mask
}

## A species' SDM cut-off between suitable and unsuitable, from the SDM's
## values across the region's land: rule "mean" = mean predicted value
## (Liu et al. 2005), "median", or a number used as is.
sdm_cutoff <- function(region_values, rule = sdm_threshold_rule) {
  if (is.numeric(rule)) return(rule)
  switch(rule,
         mean   = mean(region_values, na.rm = TRUE),
         median = median(region_values, na.rm = TRUE),
         stop("sdm_cutoff(): unknown rule '", rule, "'"))
}

## SDM values at regular points along each traced LCP (`lcp`, from 04),
## about `spacing_m` apart, in path order: one row per point, with its share
## of the path's length (step_km).
sample_link_sdm <- function(lcp, sdm, spacing_m = link_sample_spacing_m) {
  lengths_m <- as.numeric(st_length(lcp))
  n <- pmax(2, ceiling(lengths_m / spacing_m))
  pts <- st_sf(link = seq_len(nrow(lcp)), geometry = st_line_sample(lcp, n = n, type = "regular")) %>%
    st_cast("POINT", warn = FALSE)
  xy <- st_coordinates(pts)
  edges <- tibble(from = as.character(lcp$from), to = as.character(lcp$to))
  tibble(
    key     = mst_edge_keys(edges)[pts$link],
    x       = xy[, "X"],
    y       = xy[, "Y"],
    step_km = (lengths_m / n)[pts$link] / 1000,
    sdm     = terra::extract(sdm, xy)[, 1]
  )
}

## Length of the longest run of TRUE in `x` (NA counts as FALSE).
longest_run <- function(x) {
  x[is.na(x)] <- FALSE
  r <- rle(x)
  if (any(r$values)) max(r$lengths[r$values]) else 0L
}

## Habitat support of each link from its sample_link_sdm() points, against
## SDM cut-off `threshold`, one row per link:
##   length_km, mean_sdm -- path length; mean SDM along it (length-weighted)
##   share_suitable -- share of path length with SDM >= threshold
##   longest_gap_km -- longest continuous stretch below the threshold
##   gap_ratio -- longest_gap_km / the species' median dispersal distance
## classify_links() calls a link supported when gap_ratio <= gap_ratio_max
## (Beier et al. 2008).
link_habitat_support <- function(samples, threshold, dispersal_km) {
  samples %>%
    group_by(key) %>%
    summarise(length_km      = sum(step_km),
              mean_sdm       = mean(sdm, na.rm = TRUE),
              share_suitable = mean(sdm >= threshold, na.rm = TRUE),
              longest_gap_km = longest_run(sdm < threshold) * first(step_km),
              .groups = "drop") %>%
    mutate(gap_ratio = longest_gap_km / dispersal_km)
}

## Importance x habitat-support classes (a precedence matrix; e.g. Xiao et
## al. 2020). High importance = top `top_frac` of links by dprotconn_pp, or
## inter-regional and in the top `bridge_frac` (a bridge carrying almost no
## flow is not a priority just for being a bridge; bridge_frac = 1 keeps
## every bridge); supported = gap_ratio <= gap_max. Needs
## link_importance() columns, inter_regional and gap_ratio (NA = no SDM, or
## no traced LCP). importance_decile: 1 = the top 10% by dprotconn_pp.
## core = a priority link in the top `core_frac` (priority_tier "Core";
## other priority links are "Secondary").
link_classes <- c("A. Priority - protect", "B. Priority - restore",
                  "C. Supporting", "D. Lower importance, habitat gap",
                  "Priority (no habitat data)", "Lower importance (no habitat data)")
priority_tiers <- c("Core", "Secondary", "Not priority")
classify_links <- function(links, top_frac = priority_top_frac, gap_max = gap_ratio_max,
                           bridge_frac = bridge_top_frac, core_frac = core_top_frac) {
  n_top <- ceiling(top_frac * nrow(links))
  n_bridge <- ceiling(bridge_frac * nrow(links))
  n_core <- ceiling(core_frac * nrow(links))
  links %>%
    mutate(importance_rank   = rank(-dprotconn_pp, ties.method = "min"),
           importance_decile = pmin(10L, as.integer(ceiling(10 * importance_rank / n()))),
           high_importance   = importance_rank <= n_top | (inter_regional & importance_rank <= n_bridge),
           core              = high_importance & importance_rank <= n_core,
           priority_tier     = factor(case_when(core ~ priority_tiers[1],
                                                high_importance ~ priority_tiers[2],
                                                TRUE ~ priority_tiers[3]), levels = priority_tiers),
           supported         = gap_ratio <= gap_max,
           class = factor(case_when(
             is.na(supported) & high_importance ~ link_classes[5],
             is.na(supported)                   ~ link_classes[6],
             high_importance & supported        ~ link_classes[1],
             high_importance                    ~ link_classes[2],
             supported                          ~ link_classes[3],
             TRUE                               ~ link_classes[4]), levels = link_classes))
}

## 08's priority classes for one MST, without the slow irreplaceability
## term -- used by 09 on the sensitivity scenarios' MSTs: importance,
## regional networks of `candidate_g`, habitat support from `samples`
## (sample_link_sdm() points; links with none get NA, i.e. importance
## classes only), classify_links() with the setup_script.R settings.
prioritize_mst <- function(mst_g, candidate_g, pa_land_km2, region_land_km2,
                           samples = NULL, threshold = NA_real_, dispersal_km = NA_real_,
                           seed = louvain_seed) {
  links <- link_importance(mst_g, NULL, pa_land_km2, region_land_km2)
  if (is.null(links)) return(NULL)
  regions <- regional_networks(candidate_g, seed)
  support <- if (is.null(samples)) tibble(key = character(), gap_ratio = numeric())
             else link_habitat_support(samples, threshold, dispersal_km)
  links %>%
    mutate(inter_regional = regions[from] != regions[to]) %>%
    left_join(support, by = "key") %>%
    classify_links()
}

## The MST's ProtConn (%) with the links in `drop_keys` (mst_edge_keys())
## removed.
protconn_without <- function(mst_g, drop_keys, pa_land_km2, region_land_km2) {
  keys <- mst_edge_keys(igraph::as_data_frame(mst_g, what = "edges"))
  100 * graph_eca(igraph::delete_edges(mst_g, which(keys %in% drop_keys)), pa_land_km2) / region_land_km2
}

## Continuous Boyce index (Hirzel et al. 2006) with the corridors as the
## "presences": for moving windows across the background's SDM range,
## P/E = share of corridor values in the window / share of background
## (region) values. The index is the Spearman correlation of P/E with the
## window's SDM value: -1 to 1, > 0 = corridors increasingly favour higher
## suitability, ~0 = no relation. Returns list(index, curve).
boyce_index <- function(presence, background, n_windows = 101, window_frac = 0.1) {
  presence <- presence[!is.na(presence)]
  background <- background[!is.na(background)]
  if (length(presence) == 0) return(list(index = NA_real_, curve = NULL))
  w <- diff(range(background)) * window_frac
  centres <- seq(min(background) + w / 2, max(background) - w / 2, length.out = n_windows)
  pe <- vapply(centres, function(cn) {
    e <- mean(abs(background - cn) <= w / 2)
    if (e == 0) NA_real_ else mean(abs(presence - cn) <= w / 2) / e
  }, numeric(1))
  ok <- !is.na(pe)
  list(index = if (sum(ok) > 2 && sd(pe[ok]) > 0) cor(centres[ok], pe[ok], method = "spearman") else NA_real_,
       curve = tibble(sdm = centres, pe = pe))
}

## Spatially constrained null for the mean SDM value along the corridors:
## the whole set of corridor points (`xy`) is translated by a random shift
## of up to `max_shift_m` in x and y, which keeps the corridors' shape and
## spatial autocorrelation but breaks their placement relative to habitat
## (cf. torus-translation tests). Shifted points off the region's land
## (`land_mask`) are dropped; shifts keeping < half of them are redrawn.
## Returns `n_null` null means (fewer if too many shifts fail).
shift_null_means <- function(xy, sdm, land_mask, n_null = 199, max_shift_m = 1e5) {
  out <- numeric(0)
  tries <- 0
  while (length(out) < n_null && tries < 20 * n_null) {
    tries <- tries + 1
    p <- sweep(xy, 2, runif(2, -max_shift_m, max_shift_m), "+")
    on_land <- !is.na(terra::extract(land_mask, p)[, 1])
    if (mean(on_land) < 0.5) next
    out <- c(out, mean(terra::extract(sdm, p[on_land, , drop = FALSE])[, 1], na.rm = TRUE))
  }
  out
}
