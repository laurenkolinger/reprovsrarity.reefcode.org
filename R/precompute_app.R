# Group model refit at every position of the rarity boundary, for the app on the Conclusions page.
# Reads the as-published analysis objects in data/rdata/, so render those pages first.
# Run from the repository root:  Rscript R/precompute_app.R     (a few minutes on 8 cores)
# Writes data/app/precomputed.rds and places it, base64-encoded, in the app block of qmd/06_interactive.qmd.
suppressPackageStartupMessages({ library(dplyr); library(parallel) })
source("_includes/_analysis_helpers.R"); source("_includes/_group_model.R")
PROGRAMS <- c("TCRMP", "VINPS", "CSUN"); CORES <- max(1, min(8, detectCores() - 2))
pre <- lapply(PROGRAMS, function(p) {
  e <- load_latest_program(p, "aspublished"); base <- e$baseline |> arrange(rank); N <- nrow(base)
  parts <- mclapply(seq_len(N - 1), function(k) {
    b <- base; b$commonness <- ifelse(seq_len(N) <= k, "Common", "Rare")
    if (nrow(distinct(b, commonness, Reproductive_mode)) < 4) return(NULL)   # a group without taxa cannot be fit
    g <- group_counts(taxon_counts(e$cover, b, p)); m <- fit_betabinomial_retry(group_formula, g)
    if (!hessian_ok(m) || any(!is.finite(coef_log10(m)$std.error))) return(NULL)
    sl <- group_slopes_wald(m)
    list(n_common = k, classification = as.data.frame(b[, c("taxon", "meancov", "commonness", "Reproductive_mode")]),
         analysis = data.frame(year = g$year, grp = as.character(g$grp), cover = signif(g$cover_pct, 4)),
         lines = predict_groups(m, g, sort(unique(g$year))) |> transmute(year, grp = as.character(grp), cover = signif(cover, 5)),
         coef = coef_log10(m)[, c("term", "estimate", "std.error", "p.value")], fit_rows = group_fit_rows(m, g),
         slopes = sl[, c("Group", "Slope", "SE", "pct_per_year", "p.value")])
  }, mc.cores = CORES, mc.preschedule = FALSE)
  names(parts) <- seq_len(N - 1); parts <- Filter(Negate(is.null), parts)
  k_paper <- sum(base$commonness == "Common"); stopifnot(as.character(k_paper) %in% names(parts))
  stopifnot(isTRUE(all.equal(parts[[as.character(k_paper)]]$coef$estimate, e$coef_group$estimate, tolerance = 1e-6)))
  cat(p, ": boundaries fit:", length(parts), "of", N - 1, "; positions", paste(names(parts), collapse = " "), "\n")
  list(taxon_level = e$taxon_level, baseline = as.data.frame(base[, c("taxon", "rank", "meancov", "cumsumcov")]), N = N,
       k_paper = k_paper, valid_k = as.integer(names(parts)), parts = parts)
})
names(pre) <- PROGRAMS
saveRDS(pre, "data/app/precomputed.rds")
b64 <- jsonlite::base64_enc(memCompress(serialize(pre, NULL), "gzip")); b64 <- gsub("\\s", "", b64)
b64 <- substring(b64, seq(1, nchar(b64), 100), pmin(seq(100, nchar(b64) + 99, 100), nchar(b64)))
q <- readLines("qmd/06_interactive.qmd", encoding = "UTF-8")
i <- which(q == "## file: pre_b64.txt"); j <- i + which(q[-seq_len(i)] == "```")[1]
writeLines(c(q[seq_len(i)], b64, q[j:length(q)]), "qmd/06_interactive.qmd", useBytes = TRUE)
cat("app data:", length(b64), "lines in the page\n")
