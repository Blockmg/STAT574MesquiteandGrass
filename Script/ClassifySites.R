#random forest models to create land cover classifications 
# four models and eight maps at 10 cm resolution

#required packaegs: 
library(terra)
library(ranger)

#proj prep-
proj      <- "~/STAT574E/STAT574MesquiteandGrass"
data_dir  <- file.path(proj, "Data")
prep_dir  <- file.path(data_dir, "ScriptOutputs", "PrepClassifyData")
class_dir <- file.path(data_dir, "ScriptOutputs", "ClassifySites")
dir.create(class_dir, showWarnings = FALSE, recursive = TRUE)

terraOptions(memfrac = 0.6, progress = 1)
set.seed(574)

#model variables: 
vars <- c("R", "G", "B", "GCC", "RCC", "VARI", "CHM")

#load raster stacks + training data (made in PrepClassifyData.R)
stk_SRG <- rast(file.path(prep_dir, "SRG_stack10cm.tif"))
names(stk_SRG) <- c("R", "G", "B", "CHM", "GCC", "RCC", "VARI")
stk_SRG <- stk_SRG[[vars]]

stk_SRM <- rast(file.path(prep_dir, "SRM_stack10cm.tif"))
names(stk_SRM) <- c("R", "G", "B", "CHM", "GCC", "RCC", "VARI")
stk_SRM <- stk_SRM[[vars]]

tr <- readRDS(file.path(prep_dir, "training_pixels.rds"))

#==============================================================================
# Make four RF models: 
rf_SRG_random <- ranger(class ~ .,
                        data = tr[tr$layer == "SRG_random", c("class", vars)],
                        num.trees = 500)

rf_SRG_clustered <- ranger(class ~ .,
                           data = tr[tr$layer == "SRG_clustered", c("class", vars)],
                           num.trees = 500)

rf_SRM_random <- ranger(class ~ .,
                        data = tr[tr$layer == "SRM_random", c("class", vars)],
                        num.trees = 500)

rf_SRM_clustered <- ranger(class ~ .,
                           data = tr[tr$layer == "SRM_clustered", c("class", vars)],
                           num.trees = 500)

#function to call one raster stack, one model, and write the output classification (so I don't have to do this 8 times)
classify <- function(stk, model, file) {
  predict(stk, model,
          fun = function(m, d) as.integer(predict(m, d)$predictions),
          na.rm = TRUE,
          filename = file.path(class_dir, file),
          overwrite = TRUE,
          wopt = list(datatype = "INT1U"))
}

#SRG maps-----------------------------------------------------------------------
invisible(classify(stk_SRG, rf_SRG_random,    "SRG_random.tif"))
invisible(classify(stk_SRG, rf_SRG_clustered, "SRG_clustered.tif"))
invisible(classify(stk_SRG, rf_SRM_random,    "SRG_from_SRM_random.tif"))
invisible(classify(stk_SRG, rf_SRM_clustered, "SRG_from_SRM_clustered.tif"))

#SRM maps-----------------------------------------------------------------------
invisible(classify(stk_SRM, rf_SRM_random,    "SRM_random.tif"))
invisible(classify(stk_SRM, rf_SRM_clustered, "SRM_clustered.tif"))
invisible(classify(stk_SRM, rf_SRG_random,    "SRM_from_SRG_random.tif"))
invisible(classify(stk_SRM, rf_SRG_clustered, "SRM_from_SRG_clustered.tif"))