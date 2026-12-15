# ------------------------------------------------------------------
# Runs the whole flux (GPP) analysis in order. Run from the project root,
# e.g. open STAT574MesquiteandGrass.Rproj and source("Script/RQ3_flux/run_all.R").
# Needs the two AmeriFlux FLUXNET DD files in Data/ (see README.txt).
# All outputs (CSVs, PNGs, the knitted write-up) go to Data/.
# ------------------------------------------------------------------
dir.create("Data", showWarnings = FALSE)
steps <- c("fpca_flux.R",             # pooled FPCA -> fpca_*.csv
           "site_compare.R",          # site differences, rain sensitivity, trends
           "paired_scores.R",         # yearly score gap ~ rain + year
           "paired_fpca.R",           # daily difference curves, their FPCA
           "fpca_figures.R",          # Figs 1-5
           "fpca_trends.R",           # Figs 6-7
           "smoothing_sensitivity.R", # 1-61 day windows, incl. the 2017 fire step model
           "fire_spring_gpp.R")       # spring GPP before/after the fire
for (s in steps) {
  message("==== ", s)
  source(file.path("Script", "RQ3_flux", s), local = new.env())
}
rmarkdown::render("Script/RQ3_flux/FPCA_methods_results.Rmd", output_dir = "Data")
message("Done. Outputs are in Data/.")
