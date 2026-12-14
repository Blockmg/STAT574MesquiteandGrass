#Prep data and training samples for classification
# including: resample to 10cm stacks, compute variogram to get block size, 
# pull training pixels, resolve validation pt location to training samples

#outputs: 
#   SRG_stack10cm.tif, SRM_stack10cm.tif
#   block_sizes.csv
#   training_pixels.rds, training_pixel_counts.csv
#   validation_points.csv

#required packages:
library(terra)
library(sf)
library(gstat)

#set path
proj     <- "~/STAT574E/STAT574MesquiteandGrass"
data_dir <- file.path(proj, "Data")
out_dir  <- file.path(data_dir, "ScriptOutputs", "PrepClassifyData")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
#issue with missing .shx file --> rebuild in R
Sys.setenv(SHAPE_RESTORE_SHX = "YES")
terraOptions(memfrac = 0.6, progress = 1)
set.seed(574)

utm <- "EPSG:32612"
lv  <- c("woody", "grass", "bareground") #classes
cap <- 16 #pixels pulled from each training poly

#===============================================================================
# Make raster stacks
#===============================================================================
#use CHM as template
chm_SRG <- rast(file.path(data_dir, "ScriptOutputs/LidarProducts/SRG_CHM.tif"))
chm_SRG <- project(chm_SRG, utm, res = 0.1, method = "bilinear")

rgb_SRG <- rast(file.path(data_dir, "SRG_spat/result.tif"))
rgb_SRG <- rgb_SRG[[1:3]]
rgb_SRG <- project(rgb_SRG, chm_SRG, method = "average")

#prep raw bands and VI layers
red   <- rgb_SRG[[1]]
green <- rgb_SRG[[2]]
blue  <- rgb_SRG[[3]]
GCC   <- green / (red + green + blue)
RCC   <- red / (red + green + blue)
VARI  <- clamp((green - red) / (green + red - blue), -1, 1)

#make final stack
stk_SRG <- c(red, green, blue, chm_SRG, GCC, RCC, VARI)
names(stk_SRG) <- c("R", "G", "B", "CHM", "GCC", "RCC", "VARI")
writeRaster(stk_SRG, file.path(out_dir, "SRG_stack10cm.tif"),
            overwrite = TRUE, gdal = "COMPRESS=LZW")
#-------------------------------------------------------------------------------
#Same steps applied for SRM
chm_SRM <- rast(file.path(data_dir, "ScriptOutputs/LidarProducts/SRM_CHM.tif"))
chm_SRM <- project(chm_SRM, utm, res = 0.1, method = "bilinear")

rgb_SRM <- rast(file.path(data_dir, "SRM_spat/result.tif"))
rgb_SRM <- rgb_SRM[[1:3]]
rgb_SRM <- project(rgb_SRM, chm_SRM, method = "average")

red   <- rgb_SRM[[1]]
green <- rgb_SRM[[2]]
blue  <- rgb_SRM[[3]]
GCC   <- green / (red + green + blue)
RCC   <- red / (red + green + blue)
VARI  <- clamp((green - red) / (green + red - blue), -1, 1)

stk_SRM <- c(red, green, blue, chm_SRM, GCC, RCC, VARI)
names(stk_SRM) <- c("R", "G", "B", "CHM", "GCC", "RCC", "VARI")
writeRaster(stk_SRM, file.path(out_dir, "SRM_stack10cm.tif"),
            overwrite = TRUE, gdal = "COMPRESS=LZW")
# =====================================================================
# Variogram range for CV block size
# =====================================================================
pts_SRG <- spatSample(stk_SRG$GCC, 10000, method = "random",
                      na.rm = TRUE, as.points = TRUE)
pts_SRG <- st_as_sf(pts_SRG)

vg_SRG  <- variogram(GCC ~ 1, pts_SRG, cutoff = 60, width = 1)
fit_SRG <- fit.variogram(vg_SRG,
                         vgm(psill = max(vg_SRG$gamma) * 0.8, model = "Sph",
                             range = 10, nugget = min(vg_SRG$gamma)))
rng_SRG <- fit_SRG$range[2]
print(plot(vg_SRG, fit_SRG))

pts_SRM <- spatSample(stk_SRM$GCC, 10000, method = "random",
                      na.rm = TRUE, as.points = TRUE)
pts_SRM <- st_as_sf(pts_SRM)

vg_SRM  <- variogram(GCC ~ 1, pts_SRM, cutoff = 60, width = 1)
fit_SRM <- fit.variogram(vg_SRM,
                         vgm(psill = max(vg_SRM$gamma) * 0.8, model = "Sph",
                             range = 10, nugget = min(vg_SRM$gamma)))
rng_SRM <- fit_SRM$range[2]
print(plot(vg_SRM, fit_SRM))

#save block sizes to use as an input later
block_sizes <- data.frame(site = c("SRG", "SRM"),
                          block_size_m = c(rng_SRG, rng_SRM))
write.csv(block_sizes, file.path(out_dir, "block_sizes.csv"), row.names = FALSE)
block_sizes

# =====================================================================
#Prep training polygons
# =====================================================================
#read layers, drop z, add utms
poly_SRG_clu <- st_read(file.path(data_dir, "Training/training_clustered_SRG.shp"), quiet = TRUE)
poly_SRG_clu <- st_zm(poly_SRG_clu)
poly_SRG_clu <- st_transform(poly_SRG_clu, utm)

poly_SRG_ran <- st_read(file.path(data_dir, "Training/training_random_SRG.shp"), quiet = TRUE)
poly_SRG_ran <- st_zm(poly_SRG_ran)
poly_SRG_ran <- st_transform(poly_SRG_ran, utm)

poly_SRM_clu <- st_read(file.path(data_dir, "Training/training_clustered_SRM.shp"), quiet = TRUE)
poly_SRM_clu <- st_zm(poly_SRM_clu)
poly_SRM_clu <- st_transform(poly_SRM_clu, utm)

#SRM has ok CRS?
poly_SRM_ran <- st_read(file.path(data_dir, "Training/training_random_SRM.shp"), quiet = TRUE)
poly_SRM_ran <- st_zm(poly_SRM_ran)
if (is.na(st_crs(poly_SRM_ran))) st_crs(poly_SRM_ran) <- utm
poly_SRM_ran <- st_transform(poly_SRM_ran, utm)

#pixel picking func- extract info from training poly regions
get_pixels <- function(stk, poly, layer, site) {
  px <- terra::extract(stk, vect(poly), ID = TRUE, xy = TRUE)
  px$class <- poly$Classvalue[px$ID]
  px$layer <- layer #training type
  px$site  <- site
  px$poly  <- paste0(layer, "_", px$ID)
  px
}

px_SRG_clu <- get_pixels(stk_SRG, poly_SRG_clu, "SRG_clustered", "SRG")
px_SRG_ran <- get_pixels(stk_SRG, poly_SRG_ran, "SRG_random",    "SRG")
px_SRM_clu <- get_pixels(stk_SRM, poly_SRM_clu, "SRM_clustered", "SRM")
px_SRM_ran <- get_pixels(stk_SRM, poly_SRM_ran, "SRM_random",    "SRM")

tr <- rbind(px_SRG_clu, px_SRG_ran, px_SRM_clu, px_SRM_ran)
tr <- na.omit(tr) #drop pixels missing predictors

#fix sample size consistency from combined litter and grass --> keep 15 of each (and 30 baare ground, 30 canopy)
polys <- unique(tr[, c("layer", "poly", "class")])
poly_rank <- ave(seq_len(nrow(polys)), polys$layer, polys$class,
                 FUN = function(i) sample(length(i)))
max_polys <- ifelse(polys$class %in% c(2, 4), 15, 30)
polys <- polys[poly_rank <= max_polys, ]
tr <- tr[tr$poly %in% polys$poly, ]

#merge litter and grass samples into one class
tr$class <- factor(c(1, 2, 3, 2)[tr$class], levels = 1:3, labels = lv)

#limit pixel sample size per polygon (standardize samples)
pix_rank <- ave(seq_len(nrow(tr)), tr$poly, FUN = function(i) sample(length(i)))
tr <- tr[pix_rank <= cap, ]
rownames(tr) <- NULL

# save training data
counts <- table(tr$layer, tr$class)
counts                                       # pixels per layer and class
saveRDS(tr, file.path(out_dir, "training_pixels.rds"))
write.csv(as.data.frame.matrix(counts), file.path(out_dir, "training_pixel_counts.csv"))
# =====================================================================
#independent validation pts
# =====================================================================
#Class: 1 woody, 2 grass (live + dead herbs), 3 bareground, -9999 = NA

val_SRG <- st_read(file.path(data_dir, "Validation/SRG_validation_pts.shp"), quiet = TRUE)
val_SRG <- st_transform(val_SRG, utm)
xy_SRG  <- st_coordinates(val_SRG)

val_tab_SRG <- data.frame(
  site           = "SRG",
  pt_id          = seq_len(nrow(val_SRG)),
  x              = xy_SRG[, 1],
  y              = xy_SRG[, 2],
  class          = ifelse(val_SRG$Class == -9999, NA, val_SRG$Class),
  dist_random    = as.numeric(st_distance(val_SRG, st_union(poly_SRG_ran))),  # metres
  dist_clustered = as.numeric(st_distance(val_SRG, st_union(poly_SRG_clu)))
)

#SRM----------------------------------------------------------------------------
val_SRM <- st_read(file.path(data_dir, "Validation/SRM_validation_pts.shp"), quiet = TRUE)
val_SRM <- st_transform(val_SRM, utm)
xy_SRM  <- st_coordinates(val_SRM)

val_tab_SRM <- data.frame(
  site           = "SRM",
  pt_id          = seq_len(nrow(val_SRM)),
  x              = xy_SRM[, 1],
  y              = xy_SRM[, 2],
  class          = ifelse(val_SRM$Class == -9999, NA, val_SRM$Class),
  dist_random    = as.numeric(st_distance(val_SRM, st_union(poly_SRM_ran))),
  dist_clustered = as.numeric(st_distance(val_SRM, st_union(poly_SRM_clu)))
)

val <- rbind(val_tab_SRG, val_tab_SRM)
write.csv(val, file.path(out_dir, "validation_points.csv"), row.names = FALSE)

table(val$site, val$class, useNA = "ifany")
