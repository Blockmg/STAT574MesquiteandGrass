# rq2_real_data.R ------------------------------------------------------------
# RQ2 pipeline for the REAL data: classified rasters (+ optional tree points)
# -> 5 m grid cells -> pixel counts -> spatial binomial GLMs (spmodel).
# Companion to Script/RQ2_tutorial_simulated.Rmd (same steps, real inputs).
# Author: Maiya Block Ngaybe
#
# Class codes follow the group's training data (Classvalue):
#   1 = woody, 2 = grass, 3 = bare ground, 4 = litter
# ---------------------------------------------------------------------------

library(sf)
library(terra)
library(dplyr)
library(spmodel)

UTM <- "EPSG:32612"   # UTM zone 12N, meters (Santa Rita Experimental Range)
CLASS_NAMES <- c("1" = "woody", "2" = "grass", "3" = "bare", "4" = "litter")

# Some of our shapefiles are missing their .shx index file; this lets GDAL rebuild it.
Sys.setenv(SHAPE_RESTORE_SHX = "YES")

# 1. Training data: read + standardize ---------------------------------------
# Class *names* are spelled differently across files ("bare ground", "bareground",
# "Woody"...), so we key everything on Classvalue.
read_training <- function(path, site, design, who = NA) {
  x <- st_read(path, quiet = TRUE) |> st_zm()
  names(x)[tolower(names(x)) == "classvalue"] <- "Classvalue"
  x |>
    transmute(site = site, design = design, who = who,
              class_value = as.integer(Classvalue),
              class = unname(CLASS_NAMES[as.character(class_value)])) |>
    st_transform(UTM) |>
    mutate(area_m2 = as.numeric(st_area(geometry)))
}

summarise_training <- function(tr) {
  tr |>
    st_drop_geometry() |>
    group_by(site, design, who, class) |>
    summarise(n_polygons = n(), median_area_m2 = round(median(area_m2), 3), .groups = "drop") |>
    tidyr::pivot_wider(names_from = class, values_from = c(n_polygons, median_area_m2))
}

# 2. Classified raster -> analysis grid ---------------------------------------
# cls:      path to (or SpatRaster of) a SINGLE-BAND classified GeoTIFF with codes 1-4
# site:     "SRG" or "SRM"
# boundary: optional sf polygon (e.g., tower footprint or study-area circle); only
#           cells completely inside it are kept
# trees:    optional sf points (one per detected mesquite) for the tree-count predictor
# litter_as_nongrass: TRUE = litter counts as visible non-grass ground (group to decide)
prep_site <- function(cls, site, cell_m = 5, target_res = 0.25,
                      boundary = NULL, trees = NULL, litter_as_nongrass = TRUE) {
  r <- if (inherits(cls, "SpatRaster")) cls else rast(cls)
  if (nlyr(r) != 1) stop("Need a single-band raster of class codes, not an RGB(A) image.")
  names(r) <- "class"

  # (a) bring to ~target_res in meters, keeping class codes intact (modal / nearest)
  if (is.lonlat(r)) {
    lat <- mean(ext(r)[3:4])
    res_m <- res(r)[1] * 111320 * cos(lat * pi / 180)
  } else {
    res_m <- res(r)[1]
  }
  fact <- max(1, round(target_res / res_m))
  if (fact > 1) r <- aggregate(r, fact = fact, fun = "modal", na.rm = TRUE)
  if (!same.crs(r, UTM)) {
    template <- rast(project(ext(r), crs(r), UTM), res = target_res, crs = UTM)
    r <- project(r, template, method = "near")
  }

  # (b) optional study-area mask
  if (!is.null(boundary)) {
    boundary <- st_transform(st_union(boundary), UTM)
    r <- mask(crop(r, vect(boundary)), vect(boundary))
  }

  # (c) grid of cell_m x cell_m cells over the raster
  g <- st_make_grid(st_as_sfc(st_bbox(r)), cellsize = cell_m)
  cells <- st_sf(site = site, cell_id = paste0(site, "_", seq_along(g)), geometry = g)
  if (!is.null(boundary)) cells <- cells[st_within(cells, boundary, sparse = FALSE)[, 1], ]

  # (d) pixel counts per cell
  counts <- terra::extract(r, vect(cells)) |>
    group_by(ID) |>
    summarise(woody = sum(class == 1, na.rm = TRUE), grass = sum(class == 2, na.rm = TRUE),
              bare  = sum(class == 3, na.rm = TRUE), litter = sum(class == 4, na.rm = TRUE),
              n_na  = sum(is.na(class)), .groups = "drop")
  cells <- bind_cols(cells[counts$ID, ], select(counts, -ID))

  # (e) derived variables
  cells <- cells |>
    mutate(open = grass + bare + if (litter_as_nongrass) litter else 0,
           nongrass = open - grass,
           canopy_cover = woody / (woody + grass + bare + litter),
           prop_grass = grass / open)
  if (!is.null(trees)) cells$density <- lengths(st_intersects(cells, st_transform(trees, UTM)))

  # drop cells with no visible ground or mostly missing pixels
  pix_per_cell <- (cell_m / target_res)^2
  cells |> filter(open > 0, n_na < 0.5 * pix_per_cell)
}

# 3. Fit the model ladder ------------------------------------------------------
# predictor: "density" (needs tree points) or "canopy_cover" (needs only the map)
fit_rq2 <- function(cells, predictor = "canopy_cover") {
  cells$site <- factor(cells$site, levels = c("SRG", "SRM"))
  f <- as.formula(paste("cbind(grass, nongrass) ~", predictor, "+ site"))
  fits <- list(
    glm = spglm(f, data = cells, family = binomial, spcov_type = "none"),
    car = spgautor(f, data = cells, family = binomial, spcov_type = "car",
                   partition_factor = ~ site),
    sar = spgautor(f, data = cells, family = binomial, spcov_type = "sar",
                   partition_factor = ~ site)
  )
  ci <- t(sapply(fits, function(m) c(estimate = unname(coef(m)[predictor]),
                                      confint(m)[predictor, ])))
  list(fits = fits, comparison = cbind(round(ci, 4), AIC = round(sapply(fits, AIC), 1)))
}

# Example use (paths are placeholders until the classified maps exist) -------
# srg <- prep_site("data/SRG_classified.tif", "SRG")
# srm <- prep_site("data/SRM_classified.tif", "SRM")
# cells <- rbind(srg, srm)
# res <- fit_rq2(cells, predictor = "canopy_cover")
# res$comparison
