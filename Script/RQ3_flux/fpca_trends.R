# ------------------------------------------------------------------
# Full-record views of the two-site FPCA (US-SRG vs US-SRM)
# Inputs (from fpca_flux.R run on BOTH sites):
#   fpca_scores.csv, fpca_eigenfunctions.csv
# Packages: ggplot2
# Output:
#   Fig6_score_timeseries.png - PC scores at each site over the full record,
#                               plus the yearly gap between sites (shared years)
#   Fig7_difference_heatmap.png - US-SRM minus US-SRG, day of year x year,
#                               rebuilt from PC1-PC3 (where in the season the gap
#                               sits and whether it changes over time)
# ------------------------------------------------------------------
library(ggplot2)

dir_in <- getwd()   # folder holding the CSVs; "" = current working directory
f <- function(x) if (nzchar(dir_in)) file.path(dir_in, x) else x
sc  <- read.csv(f("Data/fpca_scores.csv"))
eig <- read.csv(f("Data/fpca_eigenfunctions.csv"))

vars    <- c("GPP", "ET", "NEE_VUT_REF")
var_lab <- c(GPP = "GPP", ET = "ET", NEE_VUT_REF = "NEE")
site_col <- c("US-SRG" = "#d9822b", "US-SRM" = "#1f6fb4", "SRM - SRG" = "grey20")
theme_set(theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(),
                                           strip.background = element_rect(fill = "grey95")))

# ---- Fig 6: score time series, full record + yearly gap ---------------
long <- do.call(rbind, lapply(grep("_PC", names(sc), value = TRUE), function(p)
  data.frame(pc = p, site = sc$site, yr = sc$yr, score = sc[[p]])))
gap <- do.call(rbind, lapply(unique(long$pc), function(p) {
  a <- long[long$pc == p & long$site == "US-SRM", c("yr", "score")]
  b <- long[long$pc == p & long$site == "US-SRG", c("yr", "score")]
  m <- merge(a, b, by = "yr"); data.frame(pc = p, site = "SRM - SRG", yr = m$yr, score = m$score.x - m$score.y)
}))
d6 <- rbind(long, gap)
d6$var   <- factor(var_lab[sub("_PC.*", "", d6$pc)], var_lab)
d6$PC    <- sub(".*_", "", d6$pc)
d6$panel <- factor(ifelse(d6$site == "SRM - SRG", "Gap (SRM - SRG)", "Scores"),
                   c("Scores", "Gap (SRM - SRG)"))
d6$row   <- interaction(d6$var, d6$panel, sep = ": ", lex.order = TRUE)
p6 <- ggplot(d6, aes(yr, score, colour = site)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(alpha = .5) + geom_point(size = 1.2) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = .12, linewidth = .7) +
  facet_grid(row ~ PC, scales = "free_y") +
  scale_colour_manual(values = site_col) +
  labs(x = NULL, y = "PC score", colour = NULL,
       title = "Fig. 6  PC scores over the full record (2004-2025) and the yearly gap between sites",
       subtitle = "Lines: linear trend with 95% band. Gap rows use the 18 shared years (2008-2025). Read PC meaning from Fig. 1.") +
  theme(legend.position = "top", strip.text.y = element_text(angle = 0))
ggsave("Data/Fig6_score_timeseries.png", p6, width = 10, height = 10, dpi = 200)

# ---- Fig 7: difference heatmap, DOY x year ----------------------------
yrs <- intersect(sc$yr[sc$site == "US-SRG"], sc$yr[sc$site == "US-SRM"])
d7 <- do.call(rbind, lapply(vars, function(v) {
  e <- eig[eig$var == v, ]; P <- as.matrix(e[, c("PC1", "PC2", "PC3")])
  do.call(rbind, lapply(yrs, function(y) {
    rec <- function(st) e$mu + P %*% unlist(sc[sc$site == st & sc$yr == y, paste0(v, "_PC", 1:3)])
    data.frame(var = v, yr = y, doy = e$doy, diff = as.numeric(rec("US-SRM") - rec("US-SRG")))
  }))
}))
lab7 <- c(GPP = "GPP (gC m-2 d-1)", ET = "ET (mm d-1)",
          NEE_VUT_REF = "NEE (gC m-2 d-1; + = more release at SRM)")
d7$var <- factor(lab7[d7$var], lab7)
lim <- function(x) max(abs(quantile(x, c(.01, .99))))
plots7 <- lapply(levels(d7$var), function(lv) {
  g <- d7[d7$var == lv, ]; L <- lim(g$diff)
  ggplot(g, aes(doy, yr, fill = pmax(pmin(diff, L), -L))) + geom_raster() +
    scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac", limits = c(-L, L), name = "SRM - SRG") +
    scale_x_continuous(breaks = c(1, 91, 182, 274), labels = c("Jan", "Apr", "Jul", "Oct"), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(2008, 2025, 2), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, subtitle = lv)
})
png("Data/Fig7_difference_heatmap.png", width = 8, height = 10, units = "in", res = 200)
grid::grid.newpage()
lay <- grid::grid.layout(4, 1, heights = grid::unit(c(.5, 3, 3, 3), "null"))
grid::pushViewport(grid::viewport(layout = lay))
grid::grid.text("Fig. 7  Daily gap between sites (US-SRM minus US-SRG), rebuilt from PC1-PC3",
                vp = grid::viewport(layout.pos.row = 1), gp = grid::gpar(fontsize = 12))
for (i in 1:3) print(plots7[[i]], vp = grid::viewport(layout.pos.row = i + 1))
dev.off()
cat("Wrote Fig6 and Fig7\n")
