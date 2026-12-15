# ------------------------------------------------------------------
# Spring and monsoon GPP at each site, before and after the May 2017 fire
# at US-SRG (report Section 3.3.5 and the spring GPP table in 3.3.7).
#
# Each site-period curve is rebuilt from the pooled FPCA as
#   mean curve + (site's mean PC1-PC3 scores over the period) x eigenfunctions,
# so values are slightly smoothed, as noted under the report's table.
# Input:  Data/fpca_scores.csv, Data/fpca_eigenfunctions.csv (from fpca_flux.R)
# Output: Data/fire_spring_gpp.csv
# Base R only. Run from the project root.
# ------------------------------------------------------------------
sc  <- read.csv("Data/fpca_scores.csv")
eig <- read.csv("Data/fpca_eigenfunctions.csv")
e   <- eig[eig$var == "GPP", ]
P   <- as.matrix(e[, paste0("PC", 1:3)])

spring  <- 60:151    # day of year, Mar-May
monsoon <- 182:273   # day of year, Jul-Sep

rebuild <- function(site, yrs) {
  m <- colMeans(sc[sc$site == site & sc$yr %in% yrs, paste0("GPP_PC", 1:3)])
  as.numeric(e$mu + P %*% m)
}

periods <- list("2008-2025 (all shared years)" = 2008:2025,
                "2008-2016 (before fire)"      = 2008:2016,
                "2017-2025 (after fire)"       = 2017:2025)

out <- do.call(rbind, lapply(names(periods), function(p) {
  g <- rebuild("US-SRG", periods[[p]]); m <- rebuild("US-SRM", periods[[p]])
  data.frame(period = p,
             spring_SRG  = mean(g[spring]),  spring_SRM  = mean(m[spring]),
             monsoon_SRG = mean(g[monsoon]), monsoon_SRM = mean(m[monsoon]),
             spring_peak_doy_SRG = spring[which.max(g[spring])],
             spring_peak_doy_SRM = spring[which.max(m[spring])])
}))
out$spring_gap      <- out$spring_SRM - out$spring_SRG                    # SRM - SRG, gC m-2 d-1
out$spring_gap_pct  <- 100 * out$spring_gap / out$spring_SRG              # % of SRG
out$monsoon_gap_pct <- 100 * (out$monsoon_SRM - out$monsoon_SRG) / out$monsoon_SRG

pre <- out[out$period == "2008-2016 (before fire)", ]; post <- out[out$period == "2017-2025 (after fire)", ]
cat(sprintf("Spring GPP change after the fire: US-SRG %+.0f%%, US-SRM %+.0f%%\n",
            100 * (post$spring_SRG / pre$spring_SRG - 1), 100 * (post$spring_SRM / pre$spring_SRM - 1)))
num <- sapply(out, is.numeric); out[num] <- round(out[num], 2)
print(out, row.names = FALSE)
write.csv(out, "Data/fire_spring_gpp.csv", row.names = FALSE)
