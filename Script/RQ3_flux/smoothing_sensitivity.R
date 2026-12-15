# ------------------------------------------------------------------
# Sensitivity of the FPCA to the moving-average window
#
# Refits the pooled FPCA with several smoothing windows and asks:
#   1. Does the variance explained by PC1-PC3 change?
#   2. Do the eigenfunctions keep the same shape?  (|r| with the 15-day fit,
#      after matching each PC to its closest counterpart, since PCs with
#      similar variance can swap order or flip sign)
#   3. Do the main results hold?  With two sites: paired site-gap p-values,
#      and the year trend in each difference-curve PC (the post-2017 GPP shift).
#      With one site: rain correlations and rain-adjusted year trends.
#
# Usage:  Rscript smoothing_sensitivity.R SRG_DD.csv [SRM_DD.csv]
#         or set the paths below and source() it in RStudio.
# Packages: ggplot2
# Outputs: smoothing_summary.csv, smoothing_eigenfunctions.png,
#          smoothing_results.png (and smoothing_paired_trends.csv with two sites)
# ------------------------------------------------------------------
library(ggplot2)

files <- c("Data/AMF_US-SRG_FLUXNET_FLUXMET_DD_2008-2025_v1.3_r1.csv",
           "Data/AMF_US-SRM_FLUXNET_FLUXMET_DD_2004-2025_v1.3_r1.csv")
args <- commandArgs(TRUE); if (length(args)) files <- c(args, "")[1:2]
if (!nzchar(files[1])) files[1] <- file.choose()
files <- files[nzchar(files)]

windows  <- c(1, 7, 15, 31, 61)   # days; 1 = no smoothing; 15 = the main analysis
baseline <- 15
vars     <- c("GPP", "ET", "NEE_VUT_REF")
n_pc     <- 3

# ---- data ---------------------------------------------------------
read_site <- function(f) {
  d <- read.csv(f, na.strings = "-9999")
  date <- as.Date(as.character(d$TIMESTAMP), "%Y%m%d")
  site <- sub(".*_(US-[A-Za-z0-9]+)_.*", "\\1", basename(f))
  out <- data.frame(site = site, yr = as.integer(format(date, "%Y")),
                    mon = as.integer(format(date, "%m")), doy = as.integer(format(date, "%j")),
                    GPP = (d$GPP_NT_VUT_REF + d$GPP_DT_VUT_REF) / 2,
                    ET = d$LE_F_MDS * 0.0353, NEE_VUT_REF = d$NEE_VUT_REF, P_F = d$P_F)
  out[out$doy <= 365, ]
}
dir.create("Data", showWarnings = FALSE)
dd <- do.call(rbind, lapply(files, read_site))
sites <- unique(dd$site); two_sites <- length(sites) == 2
sy <- unique(dd[, c("site", "yr")]); sy <- sy[order(sy$site, sy$yr), ]
sy$P_mons <- mapply(function(s, y) sum(dd$P_F[dd$site == s & dd$yr == y & dd$mon %in% 7:9], na.rm = TRUE), sy$site, sy$yr)
sy$P_cool <- mapply(function(s, y) {
  prev <- dd$site == s & dd$yr == y - 1 & dd$mon %in% 11:12
  if (!any(prev)) return(NA_real_)
  sum(dd$P_F[prev], na.rm = TRUE) + sum(dd$P_F[dd$site == s & dd$yr == y & dd$mon %in% 1:4], na.rm = TRUE)
}, sy$site, sy$yr)

circ_smooth <- function(x, w) {
  if (w <= 1) return(x)
  n <- length(x); h <- w %/% 2; xx <- c(x[(n - h + 1):n], x, x[1:h])
  as.numeric(stats::filter(xx, rep(1 / w, w), sides = 2))[(h + 1):(h + n)]
}
raw_curve <- function(s, y, v) {
  g <- dd[dd$site == s & dd$yr == y, ]; z <- rep(NA_real_, 365); z[g$doy] <- g[[v]]; ok <- !is.na(z)
  approx(which(ok), z[ok], xout = 1:365, rule = 2)$y
}
# raw (gap-filled, unsmoothed) curves, computed once
RAW <- lapply(setNames(vars, vars), function(v) t(mapply(raw_curve, sy$site, sy$yr, MoreArgs = list(v = v))))

fit <- function(v, w) {
  M  <- t(apply(RAW[[v]], 1, circ_smooth, w = w))
  pc <- prcomp(M, center = TRUE, scale. = FALSE)
  list(M = M, phi = pc$rotation[, 1:5], sc = pc$x[, 1:5], ve = pc$sdev^2 / sum(pc$sdev^2))
}
base <- lapply(setNames(vars, vars), fit, w = baseline)

# match each baseline PC to the most similar PC (1-5) of another fit; align sign
match_pc <- function(b, o, k) {
  r <- as.numeric(cor(b$phi[, k], o$phi))
  j <- which.max(abs(r)); list(j = j, r = abs(r[j]), sign = sign(r[j]))
}

# ---- loop over windows ---------------------------------------------
summ <- list(); eig_plot <- list(); ptr <- list(); dfit <- list()
fire_yr <- 2017                                     # first post-fire year in the step model
yrs_shared <- if (two_sites) intersect(sy$yr[sy$site == sites[1]], sy$yr[sy$site == sites[2]]) else NULL
for (w in windows) for (v in vars) {
  o <- if (w == baseline) base[[v]] else fit(v, w)
  for (k in 1:n_pc) {
    m <- match_pc(base[[v]], o, k)
    s <- m$sign * o$sc[, m$j]                       # sign-aligned scores
    eig_plot[[paste(w, v, k)]] <- data.frame(window = w, var = v, pc = paste0("PC", k), doy = 1:365,
                                             phi = m$sign * o$phi[, m$j])
    row <- data.frame(window = w, var = v, pc = k, matched_pc = m$j, var_expl = o$ve[m$j],
                      r_with_baseline = m$r)
    if (two_sites) {
      a <- s[sy$site == "US-SRM" & sy$yr %in% yrs_shared]; b <- s[sy$site == "US-SRG" & sy$yr %in% yrs_shared]
      t <- t.test(a - b)
      row$gap <- mean(a - b); row$p_gap <- t$p.value
    } else {
      row$rho_Pmons <- cor(s, sy$P_mons, method = "spearman")
      row$rho_Pcool <- cor(s, sy$P_cool, method = "spearman", use = "complete.obs")
      row$p_yr_rain_adj <- summary(lm(s ~ P_mons + P_cool + yr, data = cbind(sy, s = s)))$coefficients["yr", 4]
    }
    summ[[paste(w, v, k)]] <- row
  }
  # two sites: FPCA of difference curves, year trend of each PC
  if (two_sites) {
    D <- o$M[sy$site == "US-SRM" & sy$yr %in% yrs_shared, ] - o$M[sy$site == "US-SRG" & sy$yr %in% yrs_shared, ]
    pd <- prcomp(D, center = TRUE, scale. = FALSE)
    rain <- data.frame(yr = yrs_shared,
      P_mons = sapply(yrs_shared, function(y) mean(sy$P_mons[sy$yr == y])),
      P_cool = sapply(yrs_shared, function(y) mean(sy$P_cool[sy$yr == y])))
    dfit[[paste(w, v)]] <- list(window = w, var = v, rot = pd$rotation[, 1:n_pc],
                                x = pd$x[, 1:n_pc], rain = rain)   # kept for the fire-step check
    for (k in 1:n_pc) {
      ct <- summary(lm(pd$x[, k] ~ P_mons + P_cool + yr, data = rain))$coefficients
      ptr[[paste(w, v, k)]] <- data.frame(window = w, var = v, diff_pc = k,
        var_expl = pd$sdev[k]^2 / sum(pd$sdev^2), p_yr = ct["yr", 4],
        p_mons = ct["P_mons", 4], p_cool = ct["P_cool", 4])
    }
  }
}
summ <- do.call(rbind, summ); num <- sapply(summ, is.numeric); summ[num] <- round(summ[num], 4)
write.csv(summ, "Data/smoothing_summary.csv", row.names = FALSE)
cat("\n== Eigenfunction stability (|r| with the", baseline, "day fit) ==\n")
print(reshape(summ[, c("window", "var", "pc", "r_with_baseline")], idvar = c("var", "pc"),
              timevar = "window", direction = "wide"), row.names = FALSE)
if (two_sites) {
  ptr <- do.call(rbind, ptr); ptr[, 4:7] <- round(ptr[, 4:7], 4)
  write.csv(ptr, "Data/smoothing_paired_trends.csv", row.names = FALSE)
  cat("\n== Year trend p-values of difference-curve PCs, by window ==\n")
  print(reshape(ptr[, c("window", "var", "diff_pc", "p_yr")], idvar = c("var", "diff_pc"),
                timevar = "window", direction = "wide"), row.names = FALSE)

  # ---- Fire step on the GPP spring-gap mode, by window ----
  # Difference-curve PCs are matched to the baseline window's PC3 (largest |r| between
  # eigenfunctions) and sign-aligned, so every window tests the same spring-gap shape.
  base <- dfit[[paste(baseline, "GPP")]]; target <- base$rot[, 3]
  step <- do.call(rbind, lapply(dfit[sapply(dfit, function(f) f$var == "GPP")], function(f) {
    r <- as.numeric(cor(f$rot, target)); k <- which.max(abs(r)); sg <- sign(r[k])
    d <- cbind(f$rain, s = sg * f$x[, k], post = as.integer(f$rain$yr >= fire_yr))
    m_step  <- lm(s ~ post + P_mons + P_cool, data = d)
    m_trend <- lm(s ~ yr + P_mons + P_cool, data = d)
    ct <- summary(m_step)$coefficients
    data.frame(window = f$window, matched_pc = k, r_with_baseline = round(abs(r[k]), 3),
               step = round(ct["post", 1], 2), se = round(ct["post", 2], 2), p_step = signif(ct["post", 4], 3),
               mean_pre = round(mean(d$s[d$post == 0]), 2), mean_post = round(mean(d$s[d$post == 1]), 2),
               aic_step = round(AIC(m_step), 1), aic_trend = round(AIC(m_trend), 1))
  }))
  step <- step[order(step$window), ]
  write.csv(step, "Data/smoothing_fire_step.csv", row.names = FALSE)
  cat("\n== Fire step in GPP spring-gap mode (matched to", baseline, "day PC3), by window ==\n")
  print(step, row.names = FALSE)
}

# ---- plots -------------------------------------------------------------
lab <- c(GPP = "GPP", ET = "ET", NEE_VUT_REF = "NEE")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank()))
ep <- do.call(rbind, eig_plot); ep$var <- factor(lab[ep$var], lab)
ep$window <- factor(paste(ep$window, "d"), paste(windows, "d"))
p1 <- ggplot(ep, aes(doy, phi, colour = window)) + geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(linewidth = .5) + facet_grid(var ~ pc) +
  scale_colour_viridis_d(end = .9) +
  scale_x_continuous(breaks = c(1, 91, 182, 274), labels = c("Jan", "Apr", "Jul", "Oct")) +
  labs(x = NULL, y = "Eigenfunction", colour = "Window",
       title = "Eigenfunctions under different moving-average windows",
       subtitle = "Each PC matched to the 15-day fit and sign-aligned. Overlapping lines = robust to smoothing.")
ggsave("Data/smoothing_eigenfunctions.png", p1, width = 10, height = 7.5, dpi = 200)

sm <- summ; sm$var <- factor(lab[sm$var], lab); sm$pc <- paste0("PC", sm$pc)
if (two_sites) {
  sm$y <- -log10(sm$p_gap); ylab <- "-log10 p, paired site gap"
} else {
  sm$y <- -log10(sm$p_yr_rain_adj); ylab <- "-log10 p, rain-adjusted year trend"
}
p2 <- ggplot(sm, aes(window, y, colour = pc)) + geom_line() + geom_point() +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey40") +
  geom_hline(yintercept = -log10(0.05 / 9), linetype = 3, colour = "grey40") +
  facet_wrap(~ var) + scale_x_continuous(breaks = windows) +
  labs(x = "Moving-average window (days)", y = ylab, colour = NULL,
       title = "Do the main results depend on the smoothing window?",
       subtitle = "Dashed: p = 0.05. Dotted: Bonferroni p = 0.0056. Flat lines = robust.")
ggsave("Data/smoothing_results.png", p2, width = 9, height = 3.8, dpi = 200)
cat("\nWrote smoothing_summary.csv, smoothing_eigenfunctions.png, smoothing_results.png",
    if (two_sites) ", smoothing_paired_trends.csv" else "", "\n")
