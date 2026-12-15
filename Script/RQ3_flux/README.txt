Flux tower FPCA analysis: US-SRG vs US-SRM (report Section 3.3, "Analyzing Flux Trends")
Author: Brandon Mayer

DATA
Download the AmeriFlux FLUXNET product (ONEFlux v1.3, release r1) for both sites from
https://ameriflux.lbl.gov and put the daily (DD) files in the project's Data/ folder:
  Data/AMF_US-SRG_FLUXNET_FLUXMET_DD_2008-2025_v1.3_r1.csv
  Data/AMF_US-SRM_FLUXNET_FLUXMET_DD_2004-2025_v1.3_r1.csv
Data/ is not tracked by git. All scripts read from and write to Data/.

HOW TO RUN
Open STAT574MesquiteandGrass.Rproj (so the working directory is the project root), then
  source("Script/RQ3_flux/run_all.R")
or run the scripts one at a time in this order:

1. fpca_flux.R               Pooled FPCA of daily GPP, ET, NEE (both sites).
                             -> fpca_scores.csv, fpca_eigenfunctions.csv, fpca_varexp.csv, FPCA_R.png
2. site_compare.R            Site differences, rain sensitivity, divergence trends.
3. paired_scores.R           Yearly SRM - SRG score gap ~ rain + year. -> paired_score_models.csv
4. paired_fpca.R             Functional paired analysis on daily difference curves.
                             -> paired_fpca_*.csv, paired_fpca_meandiff.png, paired_fpca_modes.png
5. fpca_figures.R            Figs 1-5.
6. fpca_trends.R             Figs 6-7: full-record time series and difference heatmap.
7. smoothing_sensitivity.R   Refits with 1-61 day moving-average windows. Also fits the 2017 fire
                             step model vs linear trend for the GPP spring-gap mode (report 3.3.7):
                             the 15-day row of smoothing_fire_step.csv gives the step estimate and AICs.
8. fire_spring_gpp.R         Spring and monsoon GPP by site, before (2008-2016) and after (2017-2025)
                             the fire, and spring peak day. -> fire_spring_gpp.csv (report 3.3.5, 3.3.7)
9. FPCA_methods_results.Rmd  Full methods/results write-up; every number is computed when knit.

SUPPLEMENTARY (not in the report)
flux_structure_synthesis.Rmd  Vegetation structure around each tower next to the FPCA fluxes.
                              Needs Data/RQ2_cells.gpkg (add
                              st_write(cells, "Data/RQ2_cells.gpkg", delete_dsn = TRUE, quiet = TRUE)
                              to the end of the build chunk in Script/RQ2_analysis.Rmd) and the tree
                              points from Script/tree_segmentation.Rmd.

NOTES
- Cool-season rain (P_cool) = Nov-Dec of the previous year + Jan-Apr; each site's first year is NA.
- Packages: base R for 1-4, 7 (core) and 8; ggplot2 for figures; rmarkdown/knitr and here for the
  .Rmd files; sf for the supplementary .Rmd; gridExtra optional.
