#compute LiDAR Products

#required packages
library(terra)
library(lidR)

#load lidar point clouds from data folder for both sites (SRM and SRG). These are raw points with no classification. 
SRM_pts <- readLAS("./Data/SRM_spat/cloud_merged.las")
SRM_pts <- classify_noise(SRM_pts, ivf(res = 3, n = 10))
SRM_pts <- filter_poi(SRM_pts, Classification != LASNOISE)

SRG_pts <- readLAS("./Data/SRG_spat/cloud_merged.las")
SRG_pts <- classify_noise(SRG_pts, ivf(res = 3, n = 10))
SRG_pts <- filter_poi(SRG_pts, Classification != LASNOISE)

SRM_clasd <- classify_ground(SRM_pts, algorithm = csf(sloop_smooth = F,
                                                      class_threshold = 0.1, cloth_resolution = 0.5, rigidness = 2))
SRG_clasd <- classify_ground(SRG_pts, algorithm = csf(sloop_smooth = F,
                                                      class_threshold = 0.1, cloth_resolution = 0.5, rigidness = 2))

SRM_ground <- filter_poi(SRM_clasd, Classification == 2)
SRG_ground <- filter_poi(SRG_clasd, Classification == 2)

#use classified ground points to compute DTM
SRM_DTM <- rasterize_terrain(SRM_ground, res = 0.1,
                             algorithm = knnidw(k = 10, p = 2))
SRG_DTM <- rasterize_terrain(SRG_ground, res = 0.1,
                             algorithm = knnidw(k = 10, p = 2))

#use classified points to compute DSM
SRM_DSM <- rasterize_canopy(SRM_clasd, res = SRM_DTM,
                            algorithm = p2r(subcircle = 0.05, na.fill = tin()))
SRG_DSM <- rasterize_canopy(SRG_clasd, res = SRG_DTM,
                            algorithm = p2r(subcircle = 0.05, na.fill = tin()))

#create canopy height model (CHM) by subtracting the DTM from the DSM
SRM_CHM <- SRM_DSM - SRM_DTM
SRG_CHM <- SRG_DSM - SRG_DTM

# clean up negatives from noise
SRM_CHM[SRM_CHM < 0] <- 0
SRG_CHM[SRG_CHM < 0] <- 0

#save outputs
writeRaster(SRM_DTM, "./Data/ScriptOutputs/LidarProducts/SRM_DTM.tif", overwrite = TRUE)
writeRaster(SRM_DSM, "./Data/ScriptOutputs/LidarProducts/SRM_DSM.tif", overwrite = TRUE)
writeRaster(SRM_CHM, "./Data/ScriptOutputs/LidarProducts/SRM_CHM.tif", overwrite = TRUE)

writeRaster(SRG_DTM, "./Data/ScriptOutputs/LidarProducts/SRG_DTM.tif", overwrite = TRUE)
writeRaster(SRG_DSM, "./Data/ScriptOutputs/LidarProducts/SRG_DSM.tif", overwrite = TRUE)
writeRaster(SRG_CHM, "./Data/ScriptOutputs/LidarProducts/SRG_CHM.tif", overwrite = TRUE)

#===============================================================================
#compute topographic wetness index (TWI) from the DTMs
#TWI = ln(specific catchment area / tan(slope))

calc_twi <- function(dtm, twi_res = 1) {
  #aggregate cells to reduce noise 
  dtm_coarse <- aggregate(dtm, fact = round(twi_res / res(dtm)[1]),
                          fun = "mean", na.rm = TRUE)
  
  slope   <- terrain(dtm_coarse, v = "slope", unit = "radians")
  flowdir <- terrain(dtm_coarse, v = "flowdir")
  flowacc <- flowAccumulation(flowdir)
  
  #compute specific catchment area (SCA)
  sca <- (flowacc + 1) * res(dtm_coarse)[1]
  
  #reassign 0 value cells to a small value to avoid division issues
  tan_slope <- ifel(tan(slope) < 0.001, 0.001, tan(slope))
  
  log(sca / tan_slope)
}

#apply twi function
SRM_TWI <- calc_twi(SRM_DTM, twi_res = 1)
SRG_TWI <- calc_twi(SRG_DTM, twi_res = 1)

#save outputs
writeRaster(SRM_TWI, "./Data/ScriptOutputs/LidarProducts/SRM_TWI.tif", overwrite = TRUE)
writeRaster(SRG_TWI, "./Data/ScriptOutputs/LidarProducts/SRG_TWI.tif", overwrite = TRUE)

#===============================================================================
#ISSUE WITH NIR BAND- DO NOT USE NDVI!!

#create NDVI layers

# #short function to calc NDVI
# calc_ndvi <- function(path) {
#   img <- rast(path)
#   red <- img[[1]]
#   nir <- img[[4]]
#   
#   ndvi <- (nir - red) / (nir + red)
#   
#   #set -inf cells to NA to keep raster clean
#   ndvi[is.infinite(ndvi)] <- NA
#   names(ndvi) <- "NDVI"
#   ndvi
# }
# 
# #apply NDVI function
# SRM_NDVI <- calc_ndvi("./Data/SRM_spat/result.tif")
# SRG_NDVI <- calc_ndvi("./Data/SRG_spat/result.tif")

#===============================================================================
#classify CHM into three height classes (CHM in meters)

#define reclass bins (here, I use 0-20cm and 20cm-10m)
chm_rcl <- matrix(c(0.0, 0.2,  1,
                    0.2, 10,   2),
                  ncol = 3, byrow = TRUE)
#add labels to define class (in meters)
chm_labels <- data.frame(id = 1:2,
                         class = c("0-0.2m", "0.2-10m"))

#make a small function with the objs defined above
classify_chm <- function(chm) {
  chm_class <- classify(chm, chm_rcl, right = FALSE, include.lowest = TRUE)
  levels(chm_class) <- chm_labels
  names(chm_class) <- "CHM_class"
  chm_class
}
#apply CHM classiification function
SRM_CHM_class <- classify_chm(SRM_CHM)
SRG_CHM_class <- classify_chm(SRG_CHM)

#save outputs
writeRaster(SRM_CHM_class, "./Data/ScriptOutputs/LidarProducts/SRM_CHM_class.tif",
            overwrite = TRUE, datatype = "INT1U")
writeRaster(SRG_CHM_class, "./Data/ScriptOutputs/LidarProducts/SRG_CHM_class.tif",
            overwrite = TRUE, datatype = "INT1U")