# Write the derived tables in data/derived/ from the as-published analysis objects in data/rdata/.
# Run from the repository root after the as-published pages are rendered:  Rscript R/derived_tables.R
# Each .csv gets a .txt sidecar with the description of the table and of each column.
source("_includes/_analysis_helpers.R")
OUT <- "data/derived"
notes <- c(
  taxon = "coral taxon (species for TCRMP and VINPS, genus for CSUN) or octocoral species", year = "survey year", site = "survey site",
  meancov = "mean percent cover during the baseline period", meandens = "mean colony density during the baseline period (colonies per square meter)",
  rank = "abundance rank (1 = most abundant)", commonness = "Common if within the top 90% of cumulative baseline abundance, otherwise Rare",
  Reproductive_mode = "reproductive mode (Broadcaster or Brooder; blank where unknown)", category = "rarity category (Common or Rare)",
  k = "survey points that fell on the group", N = "survey points in the protocol at one site in one year", cover_pct = "percent cover of the group",
  yearind = "years since the first survey year", grp = "rarity category and reproductive mode", term = "model term",
  estimate = "coefficient estimate", std.error = "standard error", statistic = "test statistic", p.value = "P value",
  Group = "rarity category and reproductive mode", Slope = "annual slope of the group", SE = "standard error of the slope",
  lo95 = "lower limit of the 95% confidence interval", hi95 = "upper limit of the 95% confidence interval", pct_per_year = "annual percent change, 100 x (10^slope - 1)",
  normcov = "share of total baseline cover", cumsumcov = "cumulative share of baseline cover", normdens = "share of total baseline density", cumsumdens = "cumulative share of baseline density",
  coralSpecies = "species code", genus = "genus", species = "species, or group of species not separated in the field", name = "full name", coldens = "colony density (colonies per square meter)", coldensLog = "log10 of colony density",
  yrf = "survey year as a factor", series = "site and group, the unit of the year-to-year correlation", reproductive_mode = "reproductive mode as recorded in the octocoral table",
  halving_years = "years to halve at the slope of the group (blank where the slope is not negative)")
save_table <- function(d, name, description) {
  d <- as.data.frame(d); d <- d[, !vapply(d, is.list, logical(1)), drop = FALSE]
  write.csv(d, file.path(OUT, paste0(name, ".csv")), row.names = FALSE, na = "")
  cols <- vapply(names(d), function(v) sprintf("%s (%s): %s", v, class(d[[v]])[1], if (v %in% names(notes)) notes[[v]] else gsub("_", " ", v)), "")
  writeLines(c(paste0("filename: ", name, ".csv"), paste0("description: ", description), paste0("rows: ", nrow(d)), "", "columns:", cols), file.path(OUT, paste0(name, ".txt")))
}
for (p in c("TCRMP", "VINPS", "CSUN", "octocoral")) {
  e <- load_latest_program(p, "aspublished"); octo <- p == "octocoral"; id <- paste0("pub_rarity_", if (octo) "octo" else tolower(p))
  save_table(e$analysis_data, paste0(id, "_analysis_dataset"), if (octo) "Colony density of each group at each site and year, the data of the linear model." else paste0("Survey points on each group at each site and year, the data of the group model for ", p, "."))
  save_table(e$baseline, paste0(id, "_baseline_classification"), paste0("Baseline abundance ranking, rarity category, and reproductive mode of each taxon, ", p, "."))
  save_table(if (octo) e$coef_robust else e$coef_group, paste0(id, "_model_coefficients"), if (octo) "Coefficients of the linear model of log10 colony density, with HC3 standard errors." else paste0("Coefficients of the group model (beta-binomial mixed model) in log10 odds of cover, with Wald z tests, ", p, "."))
  save_table(e$group_slopes, paste0(id, "_group_slopes"), if (octo) "Annual slope of each group in log10 colony density, with HC3 standard errors." else paste0("Annual slope of each group in log10 odds of cover, from the group model, ", p, "."))
}
