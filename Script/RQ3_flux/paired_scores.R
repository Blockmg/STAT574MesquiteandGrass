# Paired analysis of PC scores: model the yearly SRM - SRG difference directly.
# Input: fpca_scores.csv (both sites). Base R only.
scores_file <- "Data/fpca_scores.csv"            # path, or "" to choose in a dialog
args <- commandArgs(TRUE); if (length(args)) scores_file <- args[1]
if (!nzchar(scores_file)) scores_file <- file.choose()
s <- read.csv(scores_file)
pcs <- grep("_PC", names(s), value = TRUE)
a <- s[s$site == "US-SRM", ]; b <- s[s$site == "US-SRG", ]
w <- merge(a, b, by = "yr", suffixes = c(".srm", ".srg"))
# rain covariates: mean of the two towers (they are a few km apart)
w$P_mons <- (w$P_mons.srm + w$P_mons.srg) / 2
w$P_cool <- (w$P_cool.srm + w$P_cool.srg) / 2
w$yr_c   <- w$yr - mean(w$yr)
# centre rain so the intercept = gap in an average-rain year
w$P_mons <- w$P_mons - mean(w$P_mons, na.rm = TRUE)
w$P_cool <- w$P_cool - mean(w$P_cool, na.rm = TRUE)
out <- do.call(rbind, lapply(pcs, function(p) {
  w$d <- w[[paste0(p, ".srm")]] - w[[paste0(p, ".srg")]]
  m  <- lm(d ~ P_mons + P_cool + yr_c, data = w)
  ct <- summary(m)$coefficients
  data.frame(pc = p, n = nobs(m), mean_gap = ct["(Intercept)", 1], p_gap = ct["(Intercept)", 4],
             b_mons_per100mm = 100 * ct["P_mons", 1], p_mons = ct["P_mons", 4],
             b_cool_per100mm = 100 * ct["P_cool", 1], p_cool = ct["P_cool", 4],
             b_yr_per_decade = 10 * ct["yr_c", 1], p_yr = ct["yr_c", 4],
             R2 = summary(m)$r.squared)
}))
out[, -1] <- round(out[, -1], 3)
print(out, row.names = FALSE)
write.csv(out, "Data/paired_score_models.csv", row.names = FALSE)
