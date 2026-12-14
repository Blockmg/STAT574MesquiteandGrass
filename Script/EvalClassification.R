#Evaluating the classification outputs' performing CV

#Required Packages: 
library(terra)
library(sf)
library(ranger)
library(blockCV)

set.seed(574)

# Proj set up: -----------------------------------------------------------------
proj      <- "~/STAT574E/STAT574MesquiteandGrass"
prep_dir  <- file.path(proj, "Data", "ScriptOutputs", "PrepClassifyData")
class_dir <- file.path(proj, "Data", "ScriptOutputs", "ClassifySites")

tr  <- readRDS(file.path(prep_dir, "training_pixels.rds"))
val <- read.csv(file.path(prep_dir, "validation_points.csv"))
bs  <- read.csv(file.path(prep_dir, "block_sizes.csv"))
val <- val[!is.na(val$class), ]                       # drop unlabelled points

lv   <- c("woody", "grass", "bareground")
vars <- c("R", "G", "B", "GCC", "RCC", "VARI", "CHM")

info <- data.frame(
  map = c("SRG_random", "SRG_clustered", "SRG_from_SRM_random", "SRG_from_SRM_clustered",
          "SRM_random", "SRM_clustered", "SRM_from_SRG_random", "SRM_from_SRG_clustered"),
  site      = rep(c("SRG", "SRM"), each = 4),
  design    = rep(c("random", "clustered"), 4),
  same_site = rep(c(TRUE, TRUE, FALSE, FALSE), 2)
)
own <- info$map[info$same_site]

# function to computer overall accuracy, class F1, mean F1
score <- function(obs, pred) {
  cm <- table(obs, pred)
  f1 <- 2 * diag(cm) / (rowSums(cm) + colSums(cm))
  f1[is.na(f1)] <- 0
  c(OA = sum(diag(cm)) / sum(cm), F1 = f1, meanF1 = mean(f1))
}
#===============================================================================
# accuracy from indep validation points
results <- list()
acc <- NULL

for (i in 1:nrow(info)) {
  m <- info$map[i]
  v <- val[val$site == info$site[i], ]
  r <- rast(file.path(class_dir, paste0(m, ".tif")))
  pred <- terra::extract(r, vect(v, geom = c("x", "y"), crs = "EPSG:32612"))[, 2]
  
  d <- data.frame(pt   = v$pt_id,
                  obs  = factor(v$class, levels = 1:3, labels = lv),
                  pred = factor(pred, levels = 1:3, labels = lv),
                  dist = v[[paste0("dist_", info$design[i])]])
  d <- d[!is.na(d$pred), ]                            # drop points outside the map
  results[[m]] <- d
  
  s  <- score(d$obs, d$pred)
  ci <- binom.test(sum(d$obs == d$pred), nrow(d))$conf.int
  
  #check excluding validation pts close to trainng polys
  far_OA <- NA
  if (info$same_site[i]) {
    far <- d[d$dist > 6, ]
    far_OA <- mean(far$obs == far$pred)
  }
  
  acc <- rbind(acc, data.frame(map = m, n = nrow(d),
                               OA = s[["OA"]], CI_low = ci[1], CI_high = ci[2],
                               meanF1 = s[["meanF1"]],
                               F1_woody = s[["F1.woody"]],
                               F1_grass = s[["F1.grass"]],
                               F1_bare  = s[["F1.bareground"]],
                               OA_beyond_6m = far_OA))
}

acc_print <- acc
acc_print[, -(1:2)] <- round(acc_print[, -(1:2)], 3)
print(acc_print, row.names = FALSE)

#confusion mat
for (m in info$map) {
  cm <- table(observed = results[[m]]$obs, predicted = results[[m]]$pred)
  cat("\n", m, "\n")
  print(cm)
  print(round(prop.table(cm, 1), 2))
}


# ==============================================================================
#McNemar test
for (s in c("SRG", "SRM")) {
  a <- results[[paste0(s, "_random")]]
  b <- results[[paste0(s, "_clustered")]]
  stopifnot(identical(a$pt, b$pt))                    # same points in the same order
  
  tab <- table(random_correct    = factor(a$obs == a$pred, c(FALSE, TRUE)),
               clustered_correct = factor(b$obs == b$pred, c(FALSE, TRUE)))
  cat("\n", s, ": p =", signif(mcnemar.test(tab)$p.value, 2), "\n")
  print(tab)
}


#===============================================================================
#===============================================================================
#===============================================================================
#testing CV: random vs block

#4 folds
cv_accuracy <- function(d, folds) {
  pred <- factor(rep(NA, nrow(d)), levels = lv)
  for (k in 1:4) {
    rf <- ranger(class ~ ., data = d[folds != k, c("class", vars)])
    pred[folds == k] <- predict(rf, d[folds == k, ])$predictions
  }
  mean(pred == d$class)
}

layers <- split(tr, tr$layer)

cv_random <- sapply(layers, function(d) {
  folds <- sample(rep(1:4, length.out = nrow(d)))
  cv_accuracy(d, folds)
})

cv_block <- sapply(layers, function(d) {
  pts <- st_as_sf(d, coords = c("x", "y"), crs = 32612)
  folds <- cv_spatial(pts, column = "class", k = 4,
                      size = bs$block_size_m[bs$site == d$site[1]],
                      hexagon = FALSE, iteration = 50,
                      progress = FALSE, plot = FALSE, report = FALSE)$folds_ids
  cv_accuracy(d, folds)
})

valid_OA <- acc$OA[match(own, acc$map)]

cv_results <- data.frame(map               = own,
                         random_CV         = cv_random[own],
                         block_CV          = cv_block[own],
                         validation        = valid_OA,
                         random_overstates = cv_random[own] - valid_OA,
                         block_overstates  = cv_block[own] - valid_OA)
cv_results[, -1] <- round(cv_results[, -1], 3)

print(cv_results, row.names = FALSE)


#visualize classifications------------------------------------------------------

cols <- c("darkblue", "#009E73", "#E69F00")
colour_table <- data.frame(value = 1:3, color = cols)

par(mfrow = c(2, 4), oma = c(3, 3, 3, 0))

for (i in 1:nrow(info)) {
  r <- rast(file.path(class_dir, paste0(info$map[i], ".tif")))
  title <- ifelse(info$design[i] == "random", "Random", "Clustered")
  
  plot(r, col = colour_table, legend = FALSE, axes = FALSE, box = FALSE,
       main = title, mar = c(1, 1, 3, 1))
}

mtext(c("Trained at the same site", "Trained at the other site"),
      side = 3, outer = TRUE, at = c(0.25, 0.75), line = 1, font = 2)
mtext(c("SRG", "SRM"), side = 2, outer = TRUE, at = c(0.75, 0.25), line = 1, font = 2)

#Legend at bottom
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()

legend("bottom",
       legend = c("Woody", "Herbaceous (grass + litter)", "Bare ground"),
       fill = cols,
       horiz = TRUE,
       bty = "n",
       cex = 1.5)

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
