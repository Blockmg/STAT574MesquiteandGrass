# Path to the scores file. Edit this, or leave it "" to pick the file in a dialog.
# (Command line: Rscript site_compare.R path/to/fpca_scores.csv also works.)
scores_file <- "Data/fpca_scores.csv"
args <- commandArgs(TRUE)
if (length(args)) scores_file <- args[1]
if (!nzchar(scores_file)) scores_file <- file.choose()
s <- read.csv(scores_file); s$site <- factor(s$site)
pcs <- grep("_PC", names(s), value = TRUE)
ov  <- subset(s, yr >= 2008)                     # overlapping years only
cat("n overlap years per site:", table(ov$site), "\n\n")
for (p in pcs) {
  f  <- as.formula(paste(p, "~ site * (P_mons + P_cool) + yr:site"))
  m  <- lm(f, data = ov)
  ct <- summary(m)$coefficients
  # paired site difference each year, with rain removed -> trend in divergence
  w  <- reshape(ov[, c("site","yr",p,"P_mons","P_cool")], idvar="yr", timevar="site", direction="wide")
  dif <- w[[paste0(p,".US-SRM")]] - w[[paste0(p,".US-SRG")]]
  pd <- t.test(dif)
  tr <- cor.test(w$yr, dif, method="spearman", exact=FALSE)
  cat(sprintf("%-16s mean SRM-SRG=%+6.2f (paired p=%.3f) | divergence trend rho=%+.2f p=%.3f\n",
      p, mean(dif), pd$p.value, tr$estimate, tr$p.value))
  keep <- grep("site|yr", rownames(ct))
  print(round(ct[keep, c(1,4), drop=FALSE], 3))
}
# rain sensitivity by site
cat("\nSpearman score vs rain, by site:\n")
for (p in pcs) for (st in levels(ov$site)) { g <- ov[ov$site==st,]
  cat(sprintf("%-16s %s  Jul-Sep %+.2f  Nov-Apr %+.2f  yr %+.2f\n", p, st,
   cor(g[[p]], g$P_mons, method="s"), cor(g[[p]], g$P_cool, method="s", use="complete.obs"), cor(g[[p]], g$yr, method="s"))) }
