# Refits of the group model (table S15), over the years analyzed in the paper.
# Reads the analysis objects that the as-published pages save in data/rdata/, so render those pages first.
# Run from the repository root:  Rscript R/refits.R     (about 5 minutes on 10 cores)
# Writes data/results/table_S15_refits.csv and data/results/one_species_per_genus_draws.csv
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(stringr); library(parallel) })
source("_includes/_analysis_helpers.R"); source("_includes/_group_model.R")
CORES <- max(1, min(8, detectCores() - 2)); PROGRAMS <- c("TCRMP", "VINPS", "CSUN")
objs <- setNames(lapply(PROGRAMS, load_latest_program, version = "aspublished"), PROGRAMS)
counts <- lapply(PROGRAMS, function(p) taxon_counts(objs[[p]]$cover, objs[[p]]$baseline, p)); names(counts) <- PROGRAMS
group <- lapply(counts, group_counts)
MODE <- "yearind:Reproductive_modeBrooder"; RARE <- "yearind:categoryRare"
four_groups <- function(d) nrow(distinct(d, category, Reproductive_mode)) == 4
cell <- function(est, se, p) sprintf("%s ± %s (%s)", fmt_num(est, 4), fmt_num(se, 4), fmt_p_cell(p))
row <- function(refit, p, mode, rarity, sm, sr, aic = "") data.frame(Refit = refit, Program = p, mode = mode, rarity = rarity, daic = aic, sig_mode = sm, sig_rarity = sr)
fit_row <- function(refit, p, g) {
  m <- fit_betabinomial_retry(group_formula, g); stopifnot(hessian_ok(m)); ct <- coef_log10(m)
  a <- ct[ct$term == MODE, ]; b <- ct[ct$term == RARE, ]
  row(refit, p, cell(a$estimate, a$std.error, a$p.value), cell(b$estimate, b$std.error, b$p.value), a$p.value < 0.05, b$p.value < 0.05)
}
rebase <- function(g) g |> mutate(yearind = year - min(year), yrf = factor(year, levels = seq(min(year), max(year))), series = droplevels(series))
out <- list()

# Year as a natural spline (3 df) for each group; coefficients as average slopes over the survey period
for (p in PROGRAMS) {
  g <- group[[p]]; B <- splines::ns(g$yearind, df = 3); g$s1 <- B[, 1]; g$s2 <- B[, 2]; g$s3 <- B[, 3]
  m <- fit_betabinomial(cbind(k, N - k) ~ (s1 + s2 + s3) * category * Reproductive_mode + (1 | site) + (1 | yrf) + ar1(yrf + 0 | series), g)
  m0 <- fit_betabinomial(group_formula, g); Tm <- max(g$yearind)
  nd <- expand.grid(yearind = c(0, Tm), category = levels(g$category), Reproductive_mode = levels(g$Reproductive_mode))
  Bn <- predict(B, nd$yearind); nd$s1 <- Bn[, 1]; nd$s2 <- Bn[, 2]; nd$s3 <- Bn[, 3]
  X <- model.matrix(~ (s1 + s2 + s3) * category * Reproductive_mode, nd); b <- fixef(m)$cond; V <- vcov(m)$cond
  sl <- function(ca, rm) { i <- nd$category == ca & nd$Reproductive_mode == rm; (X[i & nd$yearind == Tm, ] - X[i & nd$yearind == 0, ]) / Tm }
  cb <- sl("Common", "Broadcaster"); L <- list(mode = sl("Common", "Brooder") - cb, rare = sl("Rare", "Broadcaster") - cb)
  r <- lapply(L, function(v) { e <- sum(v * b); s <- sqrt(drop(t(v) %*% V %*% v)); c(e / log(10), s / log(10), 2 * pnorm(-abs(e / s))) })
  out[[length(out) + 1]] <- row("Year as a natural spline (3 df)", p, cell(r$mode[1], r$mode[2], r$mode[3]), cell(r$rare[1], r$rare[2], r$rare[3]),
                                r$mode[3] < 0.05, r$rare[3] < 0.05, fmt_num(AIC(m) - AIC(m0), 1))
}

# Species records summed to genera, with rarity classes recomputed as for CSUN
species <- read.csv(tail(sort(list.files("data/cover", "s2pt5.*csv$", full.names = TRUE)), 1))
# Mode of each genus from its species; Siderastrea, whose species differ in mode, is a broadcaster as at CSUN
modes <- reproductive_modes(".", "species"); names(modes) <- word(names(modes), 1)
modes <- modes[!duplicated(names(modes))]; modes["Siderastrea"] <- "Broadcaster"
for (p in c("TCRMP", "VINPS")) {
  d <- species |> filter(program == p, year > 2000, year < 2024, site %in% unique(objs[[p]]$cover$site)) |>
    filter(p != "TCRMP" | period == "Annual", !grepl("^Millepora|^Coral spp|^Juvenile coral", coralSpecies)) |>
    mutate(coralSpecies = fix_taxon_names(coralSpecies), taxon = case_when(coralSpecies == "Orbicella species complex" ~ "Orbicella", coralSpecies == "Branching Porites spp." ~ "Porites", TRUE ~ word(coralSpecies, 1))) |>
    group_by(year, site, period, replicate, replicatetype, date, taxon) |> summarise(perccover = sum(perccover), .groups = "drop")
  seen <- d |> filter(year <= 2005) |> group_by(taxon) |> summarise(s = max(perccover, na.rm = TRUE) > 0) |> filter(s)
  d <- d |> filter(taxon %in% seen$taxon)
  rng <- d |> group_by(taxon, site) |> summarise(s = max(perccover, na.rm = TRUE) > 0, .groups = "drop") |> filter(s)
  d <- d |> semi_join(rng, by = c("taxon", "site")) |> group_by(taxon, year, site) |> summarise(perccover = mean(perccover, na.rm = TRUE), .groups = "drop")
  base <- d |> filter(year <= 2005) |> group_by(taxon) |> summarise(meancov = mean(perccover, na.rm = TRUE)) |> filter(meancov > 0) |> arrange(desc(meancov)) |>
    mutate(commonness = ifelse(cumsum(meancov / sum(meancov)) <= 0.9, "Common", "Rare"), Reproductive_mode = unname(modes[taxon])) |> filter(!is.na(Reproductive_mode))
  cat(p, "genera:", nrow(base), "\n")
  out[[length(out) + 1]] <- fit_row("Records summed to genera", p, group_counts(taxon_counts(d, base, p)))
}

# One species per genus: 200 random draws at TCRMP that hold a taxon in each group, every combination at VINPS
draws <- list()
for (p in c("TCRMP", "VINPS")) {
  sp <- counts[[p]] |> distinct(taxon, category, Reproductive_mode) |> mutate(genus = word(taxon, 1)) |> arrange(genus, taxon)
  by_genus <- split(sp$taxon, sp$genus)
  if (p == "VINPS") { cb <- expand.grid(by_genus, stringsAsFactors = FALSE); sets <- lapply(seq_len(nrow(cb)), function(i) unname(unlist(cb[i, ]))) } else {
    set.seed(20261229); sets <- list(); ok <- 0
    while (ok < 200) {
      s <- unname(vapply(by_genus, function(v) if (length(v) == 1) v else sample(v, 1), "")); sets[[length(sets) + 1]] <- s
      if (four_groups(sp |> filter(taxon %in% s))) ok <- ok + 1
    }
  }
  fit <- which(vapply(sets, function(s) four_groups(sp |> filter(taxon %in% s)), TRUE))
  r <- mclapply(fit, function(i) {
    m <- fit_betabinomial_retry(group_formula, group_counts(counts[[p]] |> filter(taxon %in% sets[[i]])))
    if (!hessian_ok(m)) return(data.frame(program = p, draw = i, term = c(MODE, RARE), estimate = NA, std.error = NA, p.value = NA, converged = FALSE, species = paste(sets[[i]], collapse = "; ")))
    ct <- coef_log10(m); a <- ct[match(c(MODE, RARE), ct$term), ]
    data.frame(program = p, draw = i, term = a$term, estimate = a$estimate, std.error = a$std.error, p.value = a$p.value,
               converged = all(is.finite(ct$std.error)), species = paste(sets[[i]], collapse = "; "))
  }, mc.cores = CORES, mc.preschedule = FALSE)
  r <- do.call(rbind, r); draws[[p]] <- r
  cat(p, "sets drawn:", length(sets), "; fit:", length(fit), "; converged:", sum(r$converged) / 2, "\n")
  s <- lapply(c(MODE, RARE), function(t) { x <- r[r$term == t & r$converged, ]; q <- quantile(x$estimate, c(0.5, 0.025, 0.975)); n <- sum(x$p.value < 0.05)
    list(sprintf("%s [%s to %s]; P < 0.05 in %d of %d", fmt_num(q[1], 4), fmt_num(q[2], 4), fmt_num(q[3], 4), n, nrow(x)), n == nrow(x)) })
  out[[length(out) + 1]] <- row(if (p == "TCRMP") "One species per genus (200 random draws)" else "One species per genus (every combination)", p, s[[1]][[1]], s[[2]][[1]], s[[1]][[2]], s[[2]][[2]])
}

# All Orbicella records removed, every other taxon in its class of the group model
for (p in PROGRAMS) out[[length(out) + 1]] <- fit_row("Orbicella removed", p, group_counts(counts[[p]] |> filter(!grepl("^Orbicella", taxon))))

# CSUN survey effort: from 2001 only, and with a step at 2001 for each group
out[[length(out) + 1]] <- fit_row("CSUN 2001 to 2023 only", "CSUN", rebase(group$CSUN |> filter(year >= 2001)))
g <- group$CSUN |> mutate(era = as.numeric(year >= 2001))
ct <- coef_log10(fit_betabinomial(update(group_formula, . ~ . + era * category * Reproductive_mode), g)); a <- ct[ct$term == MODE, ]; b <- ct[ct$term == RARE, ]
out[[length(out) + 1]] <- row("CSUN with a step at 2001", "CSUN", cell(a$estimate, a$std.error, a$p.value), cell(b$estimate, b$std.error, b$p.value), a$p.value < 0.05, b$p.value < 0.05)

# Rarity cut moved by one to three taxa
for (dir in c(1, -1)) for (n in 1:3) for (p in PROGRAMS) {
  base <- objs[[p]]$baseline |> arrange(rank); nc <- sum(base$commonness == "Common") + dir * n
  base$commonness <- ifelse(seq_len(nrow(base)) <= nc, "Common", "Rare")
  lab <- sprintf("Rarity cut moved %d %s toward %s", n, if (n == 1) "taxon" else "taxa", if (dir > 0) "common" else "rare")
  cn <- taxon_counts(objs[[p]]$cover, base, p)
  out[[length(out) + 1]] <- if (four_groups(cn)) fit_row(lab, p, group_counts(cn)) else row(lab, p, "not estimable", "not estimable", FALSE, FALSE, "no common brooders")
}

# The years of the octocoral surveys
for (p in PROGRAMS) out[[length(out) + 1]] <- fit_row("2014 to 2023 only", p, rebase(group[[p]] |> filter(year >= 2014)))

out <- do.call(rbind, out); names(out)[3:5] <- c("Year × Reproductive mode", "Year × Rarity", "ΔAIC")
write.csv(out, "data/results/table_S15_refits.csv", row.names = FALSE)
write.csv(do.call(rbind, draws), "data/results/one_species_per_genus_draws.csv", row.names = FALSE)
print(out[, 1:5])
