# ------------------------------------------------------------------
# Paired functional analysis: US-SRM minus US-SRG, year by year.
# For each shared year, builds the smoothed daily curve at each site and
# takes the difference (SRM - SRG). Then:
#   1. Mean difference curve with a pointwise 95% CI (functional paired t-test)
#      -> WHERE in the season the sites differ, with uncertainty
#   2. FPCA of the 18 difference curves
#      -> HOW the gap varies from year to year
#   3. Difference-curve PC scores vs seasonal rain and year
#      -> what drives the gap, and whether it is changing
# Inputs: the two FLUXNET DD files. Packages: ggplot2.
# Outputs: paired_fpca_meandiff.png, paired_fpca_modes.png,
#          paired_fpca_scores.csv, paired_fpca_models.csv,
#          paired_fpca_meandiff.csv, paired_fpca_eigenfunctions.csv (for the R Markdown)
# ------------------------------------------------------------------
library(ggplot2)

file_srg <- "Data/AMF_US-SRG_FLUXNET_FLUXMET_DD_2008-2025_v1.3_r1.csv"   # path to AMF_US-SRG_..._DD_....csv ("" = choose in dialog)
file_srm <- "Data/AMF_US-SRM_FLUXNET_FLUXMET_DD_2004-2025_v1.3_r1.csv"   # path to AMF_US-SRM_..._DD_....csv
args <- commandArgs(TRUE); if (length(args) == 2) { file_srg <- args[1]; file_srm <- args[2] }
if (!nzchar(file_srg)) file_srg <- file.choose()
if (!nzchar(file_srm)) file_srm <- file.choose()

vars     <- c("GPP", "ET", "NEE_VUT_REF")
smooth_w <- 15
n_pc     <- 3

read_site <- function(f) {
  d <- read.csv(f, na.strings = "-9999")
  date <- as.Date(as.character(d$TIMESTAMP), "%Y%m%d")
  out <- data.frame(yr = as.integer(format(date, "%Y")), mon = as.integer(format(date, "%m")),
                    doy = as.integer(format(date, "%j")),
                    GPP = (d$GPP_NT_VUT_REF + d$GPP_DT_VUT_REF) / 2,
                    ET = d$LE_F_MDS * 0.0353, NEE_VUT_REF = d$NEE_VUT_REF, P_F = d$P_F)
  out[out$doy <= 365, ]
}
circ_smooth <- function(x, w) {
  n <- length(x); h <- w %/% 2; xx <- c(x[(n - h + 1):n], x, x[1:h])
  as.numeric(stats::filter(xx, rep(1 / w, w), sides = 2))[(h + 1):(h + n)]
}
curve_of <- function(d, y, v) {
  g <- d[d$yr == y, ]; z <- rep(NA_real_, 365); z[g$doy] <- g[[v]]; ok <- !is.na(z)
  circ_smooth(approx(which(ok), z[ok], xout = 1:365, rule = 2)$y, smooth_w)
}
rain_of <- function(d, y) c(
  P_mons = sum(d$P_F[d$yr == y & d$mon %in% 7:9], na.rm = TRUE),
  P_cool = if (any(d$yr == y - 1 & d$mon %in% 11:12))
             sum(d$P_F[(d$yr == y - 1 & d$mon %in% 11:12) | (d$yr == y & d$mon %in% 1:4)], na.rm = TRUE)
           else NA_real_)

dir.create("Data", showWarnings = FALSE)
srg <- read_site(file_srg); srm <- read_site(file_srm)
yrs <- sort(intersect(unique(srg$yr), unique(srm$yr)))
cat("Shared years:", min(yrs), "-", max(yrs), "(n =", length(yrs), ")\n")

# rain = mean of the two towers
rain <- as.data.frame(t(sapply(yrs, function(y) (rain_of(srg, y) + rain_of(srm, y)) / 2)))
rain$yr <- yrs

eig_rows <- list(); ve_rows <- list(); mean_rows <- list(); mode_rows <- list(); score_rows <- list(); model_rows <- list()
for (v in vars) {
  D <- t(sapply(yrs, function(y) curve_of(srm, y, v) - curve_of(srg, y, v)))   # years x 365
  n <- nrow(D)
  # 1. pointwise paired t
  m  <- colMeans(D); se <- apply(D, 2, sd) / sqrt(n); tq <- qt(.975, n - 1)
  mean_rows[[v]] <- data.frame(var = v, doy = 1:365, mean = m, lo = m - tq * se, hi = m + tq * se)
  # 2. FPCA of difference curves (centred on the mean difference)
  pc <- prcomp(D, center = TRUE, scale. = FALSE)
  ve <- pc$sdev^2 / sum(pc$sdev^2)
  for (k in 1:n_pc) {
    s <- sd(pc$x[, k])
    mode_rows[[paste(v, k)]] <- rbind(
      data.frame(var = v, pc = paste0("PC", k), doy = 1:365, y = m, curve = "Mean gap"),
      data.frame(var = v, pc = paste0("PC", k), doy = 1:365, y = m + 2 * s * pc$rotation[, k], curve = "+2 SD"),
      data.frame(var = v, pc = paste0("PC", k), doy = 1:365, y = m - 2 * s * pc$rotation[, k], curve = "-2 SD"))
    sc <- data.frame(var = v, pc = k, yr = yrs, score = pc$x[, k], rain[, c("P_mons", "P_cool")])
    score_rows[[paste(v, k)]] <- sc
    # 3. what drives the gap's shape?
    sc$P_mons <- sc$P_mons - mean(sc$P_mons, na.rm = TRUE)
    sc$P_cool <- sc$P_cool - mean(sc$P_cool, na.rm = TRUE)
    sc$yr_c   <- sc$yr - mean(sc$yr)
    ct <- summary(lm(score ~ P_mons + P_cool + yr_c, data = sc))$coefficients
    model_rows[[paste(v, k)]] <- data.frame(var = v, pc = k, var_expl = round(ve[k], 3),
      b_mons_per100mm = 100 * ct["P_mons", 1], p_mons = ct["P_mons", 4],
      b_cool_per100mm = 100 * ct["P_cool", 1], p_cool = ct["P_cool", 4],
      b_yr_per_decade = 10 * ct["yr_c", 1], p_yr = ct["yr_c", 4])
    eig_rows[[paste(v, k)]] <- data.frame(var = v, pc = k, doy = 1:365, mean_gap = m,
                                          phi = pc$rotation[, k], score_sd = s, var_expl = ve[k])
    ve_rows[[paste(v, k)]] <- data.frame(var = v, pc = paste0("PC", k), txt = sprintf("%.0f%% var.", 100 * ve[k]))
  }
}
md <- do.call(rbind, mean_rows); mo <- do.call(rbind, mode_rows)
write.csv(md, "Data/paired_fpca_meandiff.csv", row.names = FALSE)                       # used by the R Markdown
write.csv(do.call(rbind, eig_rows), "Data/paired_fpca_eigenfunctions.csv", row.names = FALSE)
write.csv(do.call(rbind, score_rows), "Data/paired_fpca_scores.csv", row.names = FALSE)
models <- do.call(rbind, model_rows); models[, -(1:2)] <- round(models[, -(1:2)], 3)
write.csv(models, "Data/paired_fpca_models.csv", row.names = FALSE)
print(models, row.names = FALSE)

lab <- c(GPP = "GPP (gC m-2 d-1)", ET = "ET (mm d-1)", NEE_VUT_REF = "NEE (gC m-2 d-1)")
md$var <- factor(lab[md$var], lab); mo$var <- factor(lab[mo$var], lab)
vl <- do.call(rbind, ve_rows); vl$var <- factor(lab[vl$var], lab)
mb <- c(1, 91, 182, 274); ml <- c("Jan", "Apr", "Jul", "Oct")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank()))

p1 <- ggplot(md, aes(doy, mean)) + geom_hline(yintercept = 0, colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#1f6fb4", alpha = .25) + geom_line(colour = "#1f3b73") +
  facet_wrap(~ var, ncol = 1, scales = "free_y") + scale_x_continuous(breaks = mb, labels = ml) +
  labs(x = NULL, y = "US-SRM minus US-SRG",
       title = "Mean daily gap between sites, with pointwise 95% CI",
       subtitle = sprintf("Paired by year, %d-%d (n = %d). Band excluding 0 = sites differ on those days.",
                          min(yrs), max(yrs), length(yrs)))
ggsave("Data/paired_fpca_meandiff.png", p1, width = 7, height = 7, dpi = 200)

p2 <- ggplot(mo, aes(doy, y, colour = curve, linetype = curve)) + geom_hline(yintercept = 0, colour = "grey70") +
  geom_line() + facet_grid(var ~ pc, scales = "free_y") +
  geom_text(data = vl, aes(x = 15, y = Inf, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1.5, size = 3) +
  scale_colour_manual(values = c("Mean gap" = "black", "+2 SD" = "#c0392b", "-2 SD" = "#2471a3")) +
  scale_linetype_manual(values = c("Mean gap" = 1, "+2 SD" = 1, "-2 SD" = 2)) +
  scale_x_continuous(breaks = mb, labels = ml) +
  labs(x = NULL, y = NULL, colour = NULL, linetype = NULL,
       title = "How the gap between sites varies from year to year (FPCA of difference curves)") +
  theme(legend.position = "bottom", strip.text.x = element_text(size = 8))
ggsave("Data/paired_fpca_modes.png", p2, width = 10, height = 8, dpi = 200)
cat("Wrote paired_fpca_meandiff.png, paired_fpca_modes.png, paired_fpca_scores.csv, paired_fpca_models.csv\n")
