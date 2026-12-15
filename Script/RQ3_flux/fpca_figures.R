# ------------------------------------------------------------------
# Figures for the two-site FPCA (US-SRG vs US-SRM)
# Needs the three files written by fpca_flux.R when run on BOTH sites:
#   fpca_scores.csv, fpca_eigenfunctions.csv, fpca_varexp.csv
# Packages: ggplot2 (install.packages("ggplot2"))
# Output: Fig1-Fig5 as PNG in the working folder
# ------------------------------------------------------------------
library(ggplot2)

dir_in <- ""   # folder holding the three CSVs; "" = current working directory
f <- function(x) if (nzchar(dir_in)) file.path(dir_in, x) else x
sc  <- read.csv(f("Data/fpca_scores.csv"))
eig <- read.csv(f("Data/fpca_eigenfunctions.csv"))
vex <- read.csv(f("Data/fpca_varexp.csv"))

sc$site <- factor(sc$site)
ov <- subset(sc, yr >= 2008)          # years both towers ran
vars <- c("GPP", "ET", "NEE_VUT_REF")
var_lab <- c(GPP = "GPP (gC m-2 d-1)", ET = "ET (mm d-1)", NEE_VUT_REF = "NEE (gC m-2 d-1)")
site_col <- c("US-SRG" = "#d9822b", "US-SRM" = "#1f6fb4")
theme_set(theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
                                           strip.background = element_rect(fill = "grey95")))
month_breaks <- c(1, 91, 182, 274)
month_labs   <- c("Jan", "Apr", "Jul", "Oct")

# ---- Fig 1: what each PC does to the mean seasonal curve -----------
f1 <- do.call(rbind, lapply(vars, function(v) {
  e <- eig[eig$var == v, ]
  do.call(rbind, lapply(1:3, function(k) {
    s <- sd(sc[[paste0(v, "_PC", k)]])
    lab <- sprintf("PC%d (%.0f%%)", k, 100 * vex$prop[vex$var == v & vex$PC == paste0("PC", k)])
    rbind(data.frame(var = v, pc = lab, doy = e$doy, y = e$mu, curve = "Mean"),
          data.frame(var = v, pc = lab, doy = e$doy, y = e$mu + 2 * s * e[[paste0("PC", k)]], curve = "+2 SD score"),
          data.frame(var = v, pc = lab, doy = e$doy, y = e$mu - 2 * s * e[[paste0("PC", k)]], curve = "-2 SD score"))
  }))
}))
f1$var <- factor(var_lab[f1$var], var_lab)
f1$pc  <- factor(sub(" .*", "", f1$pc), paste0("PC", 1:3))   # facet by PC number
lab1 <- vex; lab1$var <- factor(var_lab[lab1$var], var_lab)
lab1$pc <- factor(lab1$PC, paste0("PC", 1:3)); lab1$txt <- sprintf("%.0f%% var.", 100 * lab1$prop)
p1 <- ggplot(f1, aes(doy, y, colour = curve, linetype = curve)) + geom_line(linewidth = .6) +
  geom_text(data = lab1, aes(x = 20, y = Inf, label = txt), inherit.aes = FALSE,
            hjust = 0, vjust = 1.5, size = 3) +
  facet_grid(var ~ pc, scales = "free_y") +
  scale_colour_manual(values = c("Mean" = "black", "+2 SD score" = "#c0392b", "-2 SD score" = "#2471a3")) +
  scale_linetype_manual(values = c("Mean" = 1, "+2 SD score" = 1, "-2 SD score" = 2)) +
  scale_x_continuous(breaks = month_breaks, labels = month_labs) +
  labs(x = NULL, y = NULL, colour = NULL, linetype = NULL,
       title = "Fig. 1  Pooled FPCA: mean seasonal curve and the effect of each PC") +
  theme(legend.position = "bottom")
ggsave("Data/Fig1_eigenfunctions.png", p1, width = 10, height = 8, dpi = 200)

# ---- Fig 2: site-average seasonal curves rebuilt from PC scores ------
f2 <- do.call(rbind, lapply(vars, function(v) {
  e <- eig[eig$var == v, ]
  do.call(rbind, lapply(levels(ov$site), function(st) {
    m <- colMeans(ov[ov$site == st, paste0(v, "_PC", 1:3)])
    y <- e$mu + as.matrix(e[, paste0("PC", 1:3)]) %*% m
    data.frame(var = v, site = st, doy = e$doy, y = as.numeric(y))
  }))
}))
f2$var <- factor(var_lab[f2$var], var_lab)
p2 <- ggplot(f2, aes(doy, y, colour = site)) + geom_line(linewidth = .9) +
  facet_wrap(~ var, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = site_col) +
  scale_x_continuous(breaks = month_breaks, labels = month_labs) +
  labs(x = NULL, y = NULL, colour = NULL,
       title = "Fig. 2  Average seasonal curve at each site, 2008-2025",
       subtitle = "Pooled mean + site-mean PC1-PC3 scores") +
  theme(legend.position = "top")
ggsave("Data/Fig2_site_curves.png", p2, width = 7, height = 8, dpi = 200)

# ---- Fig 3: paired site differences (SRM - SRG), same years ----------
pcs <- grep("_PC", names(ov), value = TRUE)
f3 <- do.call(rbind, lapply(pcs, function(p) {
  w <- merge(ov[ov$site == "US-SRM", c("yr", p)], ov[ov$site == "US-SRG", c("yr", p)], by = "yr")
  t <- t.test(w[[2]] - w[[3]])
  data.frame(pc = p, est = unname(t$estimate), lo = t$conf.int[1], hi = t$conf.int[2], p = t$p.value)
}))
f3$var <- factor(var_lab[sub("_PC.*", "", f3$pc)], var_lab)
f3$PC  <- factor(sub(".*_", "", f3$pc), paste0("PC", 3:1))
f3$sig <- ifelse(f3$p < 0.05 / length(pcs), "p < 0.0056 (Bonferroni)",
                 ifelse(f3$p < 0.05, "p < 0.05", "n.s."))
p3 <- ggplot(f3, aes(est, PC, colour = sig)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  facet_wrap(~ var, ncol = 1) +
  scale_colour_manual(values = c("p < 0.0056 (Bonferroni)" = "#1f3b73", "p < 0.05" = "#5d8fc9", "n.s." = "grey60")) +
  labs(x = "Mean paired difference in PC score, US-SRM minus US-SRG (95% CI)", y = NULL, colour = NULL,
       title = "Fig. 3  Site differences in the same years (n = 18)") +
  theme(legend.position = "bottom")
ggsave("Data/Fig3_site_differences.png", p3, width = 7, height = 7, dpi = 200)

# ---- Fig 4: score vs seasonal rain, by site ---------------------------
pairs4 <- data.frame(pc = c("GPP_PC1", "ET_PC1", "ET_PC2", "GPP_PC3"),
                     rain = c("P_mons", "P_mons", "P_cool", "P_cool"))
rain_lab <- c(P_mons = "Jul-Sep precipitation (mm)", P_cool = "Nov-Apr precipitation (mm)")
f4 <- do.call(rbind, lapply(seq_len(nrow(pairs4)), function(i)
  data.frame(panel = sprintf("%s vs %s", pairs4$pc[i], sub(" \\(mm\\)", "", rain_lab[pairs4$rain[i]])),
             site = ov$site, x = ov[[pairs4$rain[i]]], y = ov[[pairs4$pc[i]]])))
f4$panel <- factor(f4$panel, unique(f4$panel))
p4 <- ggplot(f4, aes(x, y, colour = site)) + geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE, formula = y ~ x) +
  facet_wrap(~ panel, scales = "free") +
  scale_colour_manual(values = site_col) +
  labs(x = "Seasonal precipitation (mm)", y = "PC score", colour = NULL,
       title = "Fig. 4  PC scores vs seasonal rainfall: same slope, different level") +
  theme(legend.position = "top")
ggsave("Data/Fig4_scores_vs_rain.png", p4, width = 9, height = 7, dpi = 200)

# ---- Fig 5: rain-adjusted scores through time -------------------------
pcs5 <- c("GPP_PC3", "NEE_VUT_REF_PC1", "ET_PC2")
f5 <- do.call(rbind, lapply(pcs5, function(p) {
  m <- lm(as.formula(paste(p, "~ site * (P_mons + P_cool)")), data = ov, na.action = na.exclude)
  data.frame(pc = p, site = ov$site, yr = ov$yr, res = resid(m))
}))
f5$pc <- factor(f5$pc, pcs5)
p5 <- ggplot(f5, aes(yr, res, colour = site)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_point(size = 1.8) + geom_line(alpha = .4) +
  geom_smooth(method = "lm", se = TRUE, formula = y ~ x, alpha = .12) +
  facet_wrap(~ pc, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = site_col) +
  labs(x = NULL, y = "Score after removing rainfall effects", colour = NULL,
       title = "Fig. 5  Trends left after accounting for seasonal rainfall") +
  theme(legend.position = "top")
ggsave("Data/Fig5_rain_adjusted_trends.png", p5, width = 7, height = 8, dpi = 200)

cat("Wrote Fig1-Fig5 PNGs to", getwd(), "\n")
