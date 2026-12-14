# write raster stacks into various grid sizes (3, 6, 10, 30 m); detect tree tops for SRG and SRM

#required packages: 
library(terra)
library(sf)
library(lidR)

# proj set up:
proj      <- "~/STAT574E/STAT574MesquiteandGrass"
data_dir  <- file.path(proj, "Data")
prep_dir  <- file.path(data_dir, "ScriptOutputs", "PrepClassifyData")
class_dir <- file.path(data_dir, "ScriptOutputs", "ClassifySites")
lidar_dir <- file.path(data_dir, "ScriptOutputs", "LidarProducts")
out_dir   <- file.path(data_dir, "ScriptOutputs", "AggregateClassifications")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#set parameters:
design    <- "clustered"       # "clustered" or "random"
sizes     <- c(3, 6, 10, 30)   # cell side (m)
min_valid <- 75                # minimum % map coverage per cell
hmin      <- 1                 # minimum tree height (m)
ws        <- 3                 # tree search window (m)

tag <- ifelse(design == "clustered", "", paste0("_", design))

#summarize  one classified map into various sizes
grid_stack <- function(map, tops, twi, size) {
  fact <- round(size / 0.1)
  
  pct_woody <- aggregate(map == 1, fact, "mean", na.rm = TRUE, expand = FALSE) * 100
  pct_grass <- aggregate(map == 2, fact, "mean", na.rm = TRUE, expand = FALSE) * 100
  pct_bare  <- aggregate(map == 3, fact, "mean", na.rm = TRUE, expand = FALSE) * 100
  pct_valid <- aggregate(!is.na(map), fact, "mean", expand = FALSE) * 100
  
  grass_px <- aggregate(map == 2, fact, "sum", na.rm = TRUE, expand = FALSE)
  bare_px  <- aggregate(map == 3, fact, "sum", na.rm = TRUE, expand = FALSE)
  open_px  <- grass_px + bare_px
  pct_grass_open <- 100 * grass_px / open_px
  
  tree_count   <- rasterize(tops, pct_woody, field = 1, fun = "sum", background = 0)
  trees_per_m2 <- tree_count / size^2
  twi_mean     <- project(twi, pct_woody, method = "average")
  
  stk <- c(pct_woody, pct_grass, pct_bare, pct_grass_open,
           tree_count, trees_per_m2, twi_mean, grass_px, open_px)
  stk <- mask(stk, ifel(pct_valid >= min_valid, 1, NA))
  stk <- c(stk, pct_valid)
  
  names(stk) <- c("pct_woody", "pct_grass", "pct_bare", "pct_grass_open",
                  "tree_count", "trees_per_m2", "twi_mean", "grass_px", "open_px",
                  "pct_valid")
  stk
}

for (site in c("SRG", "SRM")) {
  map <- rast(file.path(class_dir, paste0(site, "_", design, ".tif")))
  chm <- rast(file.path(prep_dir, paste0(site, "_stack10cm.tif")))[[4]]
  twi <- rast(file.path(lidar_dir, paste0(site, "_TWI.tif")))
  twi <- ifel(is.finite(twi), twi, NA)
  
  #detect trees from smoothed CHM
  chm <- aggregate(chm, fact = 5, fun = "mean", na.rm = TRUE)
  chm <- focal(chm, w = 3, fun = "mean", na.rm = TRUE, na.policy = "omit")
  tops <- locate_trees(chm, lmf(ws = ws, hmin = hmin))
  st_write(tops, file.path(out_dir, paste0(site, "_tree_tops.gpkg")),
           delete_dsn = TRUE, quiet = TRUE)
  
  for (s in sizes) {
    stk <- grid_stack(map, vect(tops), twi, s)
    writeRaster(stk, file.path(out_dir, paste0(site, tag, "_grid_", s, "m.tif")),
                overwrite = TRUE)
  }
}