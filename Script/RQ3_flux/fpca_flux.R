# ------------------------------------------------------------------
# FPCA of annual flux-tower seasonal curves (FLUXNET / ONEFlux DD files)
# Each year = one function of day-of-year. Base R only (no packages).
#
# Usage:  Rscript fpca_flux.R  path/to/AMF_US-XXX_FLUXNET_FLUXMET_DD_....csv
#         (or set `files` below and source() it in RStudio)
# For a two-site comparison, list BOTH DD files in `files`: the FPCA is then
# fit on the pooled curves so PC scores are directly comparable across sites.
# ------------------------------------------------------------------

args  <- commandArgs(trailingOnly = TRUE)
files <- if (length(args)) args else c(
  "Data/AMF_US-SRG_FLUXNET_FLUXMET_DD_2008-2025_v1.3_r1.csv",   # AmeriFlux FLUXNET daily (DD) files,
  "Data/AMF_US-SRM_FLUXNET_FLUXMET_DD_2004-2025_v1.3_r1.csv"    # saved in Data/ (see README)
)
dir.create("Data", showWarnings = FALSE)
vars      <- c("GPP", "ET", "NEE_VUT_REF")
smooth_w  <- 15      # moving-window width (days) used to smooth daily curves
n_pc      <- 3

# ---- read & prepare ------------------------------------------------
read_site <- function(f) {
  d <- read.csv(f, na.strings = "-9999")
  site <- sub(".*_(US-[A-Za-z0-9]+)_.*", "\\1", basename(f))
  date <- as.Date(as.character(d$TIMESTAMP), "%Y%m%d")
  data.frame(
    site = site,
    yr   = as.integer(format(date, "%Y")),
    mon  = as.integer(format(date, "%m")),
    doy  = as.integer(format(date, "%j")),
    GPP  = (d$GPP_NT_VUT_REF + d$GPP_DT_VUT_REF) / 2,   # mean of NT & DT partitioning
    ET   = d$LE_F_MDS * 0.0353,                          # W m-2 -> mm d-1 (approx.)
    NEE_VUT_REF = d$NEE_VUT_REF,
    P_F  = d$P_F
  )
}
dd <- do.call(rbind, lapply(files, read_site))
dd <- dd[dd$doy <= 365, ]                                # drop leap day 366

# seasonal precipitation per site-year
yrs_tab <- unique(dd[, c("site", "yr")])
precip  <- do.call(rbind, lapply(seq_len(nrow(yrs_tab)), function(i) {
  g <- dd[dd$site == yrs_tab$site[i] & dd$yr == yrs_tab$yr[i], ]
  data.frame(site = yrs_tab$site[i], yr = yrs_tab$yr[i],
             P_tot  = sum(g$P_F, na.rm = TRUE),
             P_mons = sum(g$P_F[g$mon %in% 7:9], na.rm = TRUE),          # Jul-Sep
             # Nov-Apr ending in this year: Nov-Dec of the PREVIOUS year + Jan-Apr of this year.
             # NA for a site's first year, when the previous Nov-Dec was not measured.
             P_cool = {
               gp <- dd[dd$site == yrs_tab$site[i] & dd$yr == yrs_tab$yr[i] - 1 & dd$mon %in% 11:12, ]
               if (nrow(gp) == 0) NA_real_ else
                 sum(gp$P_F, na.rm = TRUE) + sum(g$P_F[g$mon %in% 1:4], na.rm = TRUE) })
}))

# ---- build a site-year x DOY matrix of smoothed curves ---------------
circ_smooth <- function(x, w) {            # circular moving average (wraps Dec->Jan)
  n <- length(x); h <- w %/% 2
  xx <- c(x[(n - h + 1):n], x, x[1:h])
  as.numeric(stats::filter(xx, rep(1 / w, w), sides = 2))[(h + 1):(h + n)]
}
curve_matrix <- function(v) {
  M <- matrix(NA_real_, nrow(precip), 365)
  for (i in seq_len(nrow(precip))) {
    g <- dd[dd$site == precip$site[i] & dd$yr == precip$yr[i], ]
    y <- rep(NA_real_, 365); y[g$doy] <- g[[v]]
    ok <- !is.na(y)
    y <- approx(which(ok), y[ok], xout = 1:365, rule = 2)$y   # fill small gaps
    M[i, ] <- circ_smooth(y, smooth_w)
  }
  M
}

# ---- FPCA (discretized: PCA of densely sampled smoothed curves) ------
results <- list()
for (v in vars) {
  M   <- curve_matrix(v)
  mu  <- colMeans(M)
  pc  <- prcomp(M, center = TRUE, scale. = FALSE)
  ve  <- pc$sdev^2 / sum(pc$sdev^2)
  phi <- pc$rotation[, 1:n_pc]               # eigenfunctions (by DOY)
  sc  <- pc$x[, 1:n_pc]                      # PC scores (one row per site-year)
  results[[v]] <- list(mu = mu, phi = phi, sc = sc, ve = ve)

  cat(sprintf("\n=== %s: variance explained %s\n", v,
              paste(round(100 * ve[1:4], 1), collapse = ", ")))
  for (k in 1:n_pc) {
    s  <- sc[, k]
    tr <- cor.test(precip$yr, s, method = "spearman", exact = FALSE)
    rm <- cor.test(precip$P_mons, s, method = "spearman", exact = FALSE)
    rc <- cor.test(precip$P_cool, s, method = "spearman", exact = FALSE)
    # trend left over after removing rainfall effects
    res <- resid(lm(s ~ P_mons + P_cool, data = precip, na.action = na.exclude))
    rr  <- cor.test(precip$yr, res, method = "spearman", exact = FALSE)
    cat(sprintf(" PC%d peak DOY %3d | trend rho=%+.2f p=%.3f | Jul-Sep rain rho=%+.2f | Nov-Apr rain rho=%+.2f p=%.3f | rain-adjusted trend rho=%+.2f p=%.3f\n",
                k, which.max(abs(phi[, k])), tr$estimate, tr$p.value,
                rm$estimate, rc$estimate, rc$p.value, rr$estimate, rr$p.value))
  }
}

# Scores table (handy for mixed models, e.g. lme4: score ~ site * P_mons + (1|yr))
scores <- cbind(precip, do.call(cbind, lapply(vars, function(v) {
  s <- results[[v]]$sc; colnames(s) <- paste0(v, "_PC", 1:n_pc); s })))
write.csv(scores, "Data/fpca_scores.csv", row.names = FALSE)

# Eigenfunctions, mean curves and variance explained (needed by fpca_figures.R)
eig <- do.call(rbind, lapply(vars, function(v) {
  r <- results[[v]]; ph <- r$phi; colnames(ph) <- paste0("PC", 1:n_pc)
  data.frame(var = v, doy = 1:365, mu = r$mu, ph) }))
write.csv(eig, "Data/fpca_eigenfunctions.csv", row.names = FALSE)
vex <- do.call(rbind, lapply(vars, function(v)
  data.frame(var = v, PC = paste0("PC", 1:n_pc), prop = results[[v]]$ve[1:n_pc])))
write.csv(vex, "Data/fpca_varexp.csv", row.names = FALSE)

# ---- figure ----------------------------------------------------------
png("Data/FPCA_R.png", width = 1400, height = 900, res = 110)
par(mfrow = c(2, 3), mar = c(4.2, 4.2, 2.5, 1))
sites <- unique(precip$site); pch_site <- c(16, 17)[match(precip$site, sites)]
for (v in c("GPP", "ET")) {
  r <- results[[v]]; doy <- 1:365
  lab <- if (v == "GPP") expression(GPP~(gC~m^-2~d^-1)) else expression(ET~(mm~d^-1))
  sd1 <- sd(r$sc[, 1]); sd2 <- sd(r$sc[, 2])
  rng <- range(r$mu + 2 * outer(rep(1, 365), c(sd1, sd2)) * r$phi[, 1:2],
               r$mu - 2 * outer(rep(1, 365), c(sd1, sd2)) * r$phi[, 1:2])
  plot(doy, r$mu, type = "l", lwd = 2, ylim = rng, xlab = "Day of year", ylab = lab,
       main = paste(v, ": mean +/- 2 SD of each PC"))
  lines(doy, r$mu + 2 * sd1 * r$phi[, 1], col = "#1f6fb4")
  lines(doy, r$mu - 2 * sd1 * r$phi[, 1], col = "#1f6fb4", lty = 2)
  lines(doy, r$mu + 2 * sd2 * r$phi[, 2], col = "#d9822b")
  lines(doy, r$mu - 2 * sd2 * r$phi[, 2], col = "#d9822b", lty = 2)
  legend("topleft", c("mean", "PC1 +", "PC1 -", "PC2 +", "PC2 -"), bty = "n", cex = .8,
         col = c("black", "#1f6fb4", "#1f6fb4", "#d9822b", "#d9822b"), lty = c(1, 1, 2, 1, 2))
  matplot(doy, r$phi[, 1:2], type = "l", lty = 1, col = c("#1f6fb4", "#d9822b"),
          xlab = "Day of year", ylab = "Loading", main = "Eigenfunctions")
  abline(h = 0, col = "grey")
  legend("bottomleft", sprintf("PC%d (%.0f%%)", 1:2, 100 * r$ve[1:2]), bty = "n",
         col = c("#1f6fb4", "#d9822b"), lty = 1)
  plot(precip$P_mons, -r$sc[, 1], col = "#1f6fb4", pch = pch_site,
       xlim = range(c(precip$P_mons, precip$P_cool), na.rm = TRUE), ylim = range(-r$sc[, 1], r$sc[, 2]),
       xlab = "Seasonal precipitation (mm)", ylab = "PC score", main = "Scores vs rainfall")
  points(precip$P_cool, r$sc[, 2], col = "#d9822b", pch = pch_site)
  legend("topleft", c("-PC1 vs Jul-Sep rain", "PC2 vs Nov-Apr rain", sites), bty = "n", cex = .8,
         col = c("#1f6fb4", "#d9822b", rep("black", length(sites))),
         pch = c(16, 16, c(16, 17)[seq_along(sites)]))
}
dev.off()

# ------------------------------------------------------------------
# OPTIONAL: the same analysis with the `fda` package (install.packages("fda")).
# B-spline smoothing with a roughness penalty, then pca.fd(). Not run here.
#
# library(fda)
# M     <- curve_matrix("GPP")                 # or build from raw daily values
# basis <- create.bspline.basis(c(1, 365), nbasis = 60, norder = 4)
# fdP   <- fdPar(basis, Lfdobj = 2, lambda = 1e3)   # tune lambda via GCV
# gfd   <- smooth.basis(1:365, t(M), fdP)$fd
# fp    <- pca.fd(gfd, nharm = 3)
# fp$varprop;  plot(fp$harmonics);  head(fp$scores)
# # fdapace::FPCA() is another option, and it handles sparse or irregular data.
# ------------------------------------------------------------------
