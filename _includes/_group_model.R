# Models of the paper, shared by the analysis pages, the Conclusions page, and the scripts in R/.
#   group model   beta-binomial mixed model of the survey points on each rarity-by-mode group
#   taxon model   the same family and fixed terms, one series per taxon and site
#   projections   year in which predicted brooder cover equals predicted broadcaster cover
#   linear model  log10 group-mean cover with HC3 standard errors (table S14, for comparison)
# Every function takes `cover`: one row per taxon, site, and year (columns taxon, site, year,
# perccover), and `baseline`: one row per taxon (taxon, commonness, Reproductive_mode).

suppressWarnings(suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(glmmTMB)
}))

# ---- labels and colors ------------------------------------------------------------------------
palette_grp <- c("Common.Broadcaster" = "#005E92", "Rare.Broadcaster" = "#5CB7EB",
                 "Common.Brooder" = "#A04103", "Rare.Brooder" = "#F1A818")
label_grp <- c("Common.Broadcaster" = "Common broadcasters", "Rare.Broadcaster" = "Rare broadcasters",
               "Common.Brooder" = "Common brooders", "Rare.Brooder" = "Rare brooders")
palette_mode <- c(Broadcaster = "#005E92", Brooder = "#A04103")
model_terms <- c("(Intercept)" = "Intercept", "yearind" = "Year", "categoryRare" = "Rarity (rare)",
  "Reproductive_modeBrooder" = "Reproductive mode (brooder)", "yearind:categoryRare" = "Year × Rarity",
  "yearind:Reproductive_modeBrooder" = "Year × Reproductive mode",
  "categoryRare:Reproductive_modeBrooder" = "Rarity × Reproductive mode",
  "yearind:categoryRare:Reproductive_modeBrooder" = "Year × Rarity × Reproductive mode")
year_terms <- c("yearind", "yearind:categoryRare", "yearind:Reproductive_modeBrooder",
                "yearind:categoryRare:Reproductive_modeBrooder")
# Year terms that sum to the slope of each group
group_L <- rbind("Common broadcasters" = c(1, 0, 0, 0), "Rare broadcasters" = c(1, 1, 0, 0),
                 "Common brooders" = c(1, 0, 1, 0), "Rare brooders" = c(1, 1, 1, 1))

# ---- number formats of the paper ---------------------------------------------------------------
fmt_num <- function(x, k) {
  s <- formatC(abs(x), format = "f", digits = k, big.mark = ",")
  ifelse(x < 0 & round(abs(x), k) > 0, paste0("−", s), s)
}
fmt_p_cell <- function(p) ifelse(p < 0.001, "< 0.001", formatC(p, format = "f", digits = 3))
fmt_cell <- function(term, est, se, p) {
  k <- ifelse(grepl("yearind", term), 4, 3)
  mapply(function(e, s, pv, kk) sprintf("%s ± %s (%s)", fmt_num(e, kk), fmt_num(s, kk), fmt_p_cell(pv)), est, se, p, k)
}

# ---- data --------------------------------------------------------------------------------------
# Points surveyed per site and year in the protocol of each program
points_per_site <- function(program, year) {
  switch(program,
    TCRMP = rep(2280, length(year)),              # 380 points x 6 transects
    VINPS = rep(6000, length(year)),              # 300 points x 20 transects
    CSUN  = ifelse(year <= 2000, 3600, 8000))     # 18, then 40 photoquadrats x 200 points
}

# Points on each taxon at each site and year
taxon_counts <- function(cover, baseline, program) {
  cover |>
    inner_join(baseline |> select(taxon, category = commonness, Reproductive_mode), by = "taxon") |>
    mutate(category = factor(category, levels = c("Common", "Rare")),
           Reproductive_mode = factor(Reproductive_mode, levels = c("Broadcaster", "Brooder")),
           N = points_per_site(program, year), k = round(perccover / 100 * N))
}

# Points on each group at each site and year (the data of the group model); zeros stay in
group_counts <- function(counts) {
  counts |>
    group_by(category, Reproductive_mode, site, year) |>
    summarise(k = sum(k), N = first(N), .groups = "drop") |>
    mutate(yearind = year - min(year), grp = interaction(category, Reproductive_mode),
           yrf = factor(year, levels = seq(min(year), max(year))),
           series = interaction(site, grp, drop = TRUE), cover_pct = 100 * k / N)
}

# ---- group model -------------------------------------------------------------------------------
group_formula <- cbind(k, N - k) ~ yearind * category * Reproductive_mode +
  (1 | site) + (1 | yrf) + ar1(yrf + 0 | series)

fit_betabinomial <- function(form, data, control = glmmTMBControl()) {
  w <- NULL
  m <- tryCatch(withCallingHandlers(
    glmmTMB(form, family = betabinomial(link = "logit"), data = data, control = control),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") }),
    error = function(e) NULL)
  if (!is.null(m)) attr(m, "warn") <- paste(unique(substr(w, 1, 80)), collapse = " | ")
  m
}
hessian_ok <- function(m) !is.null(m) && isTRUE(m$sdr$pdHess)

# For refits: when the default optimizer does not converge, refit with optim (BFGS) and keep the
# converged fit with the higher likelihood.
fit_betabinomial_retry <- function(form, data) {
  m <- fit_betabinomial(form, data)
  if (hessian_ok(m) && !grepl("false convergence", attr(m, "warn"))) return(m)
  m2 <- fit_betabinomial(form, data, glmmTMBControl(optimizer = optim, optArgs = list(method = "BFGS")))
  if (hessian_ok(m2) && (!hessian_ok(m) || logLik(m2) >= logLik(m) - 1e-6)) return(m2)
  m
}

# Fixed effects in log10 odds of cover, with Wald z tests
coef_log10 <- function(m) {
  b <- fixef(m)$cond; se <- sqrt(diag(vcov(m)$cond)); z <- b / se
  data.frame(term = names(b), estimate = b / log(10), std.error = se / log(10), statistic = z,
             p.value = 2 * pnorm(-abs(z)), row.names = NULL)
}

# Slope of each group: the sum of its year terms, with a Wald z test against zero
group_slopes_wald <- function(m) {
  b <- fixef(m)$cond; V <- vcov(m)$cond
  do.call(rbind, lapply(rownames(group_L), function(g) {
    l <- group_L[g, ]; e <- sum(l * b[year_terms])
    s <- sqrt(drop(t(l) %*% V[year_terms, year_terms] %*% l))
    data.frame(Group = g, Slope = e / log(10), SE = s / log(10),
               lo95 = (e - 1.96 * s) / log(10), hi95 = (e + 1.96 * s) / log(10),
               pct_per_year = 100 * (exp(e) - 1), p.value = 2 * pnorm(-abs(e / s)),
               halving_years = ifelse(e < 0, log(0.5) / e, NA), row.names = NULL)
  }))
}

# Rows below the coefficients in Table 1
group_fit_rows <- function(m, g) {
  v <- VarCorr(m)$cond
  c("Site SD" = fmt_num(attr(v$site, "stddev")[[1]] / log(10), 3),
    "Year SD" = fmt_num(attr(v$yrf, "stddev")[[1]] / log(10), 3),
    "Series SD" = fmt_num(attr(v$series, "stddev")[[1]] / log(10), 3),
    "Year-to-year correlation" = fmt_num(attr(v$series, "correlation")[1, 2], 2),
    "Dispersion" = fmt_num(sigma(m), 0),
    "Observations" = fmt_num(nrow(g), 0),
    "Series" = fmt_num(nlevels(droplevels(g$series)), 0))
}

# Predicted cover of each group for a site with average site and year effects
predict_groups <- function(m, g, years = seq(min(g$year), max(g$year), by = 0.25)) {
  b <- fixef(m)$cond; V <- vcov(m)$cond
  nd <- expand.grid(year = years, category = levels(g$category), Reproductive_mode = levels(g$Reproductive_mode))
  nd$yearind <- nd$year - min(g$year)
  X <- model.matrix(~ yearind * category * Reproductive_mode, nd)[, names(b)]
  eta <- drop(X %*% b); se <- sqrt(rowSums((X %*% V) * X))
  nd$grp <- interaction(nd$category, nd$Reproductive_mode)
  nd$cover <- 100 * plogis(eta); nd$lo <- 100 * plogis(eta - 1.96 * se); nd$hi <- 100 * plogis(eta + 1.96 * se)
  nd
}

# ---- taxon model -------------------------------------------------------------------------------
taxon_formula <- cbind(k, N - k) ~ yearind * category * Reproductive_mode +
  (1 + yearind | taxon) + (1 | site) + (1 | yrf) + ar1(yrf + 0 | series)

taxon_series <- function(counts) {
  seen <- counts |> group_by(taxon, site) |> summarise(seen = any(k > 0), .groups = "drop") |> filter(seen)
  counts |> semi_join(seen, by = c("taxon", "site")) |>
    mutate(yearind = year - min(year), yrf = factor(year, levels = seq(min(year), max(year))),
           series = interaction(taxon, site, drop = TRUE))
}
taxon_fit_rows <- function(m, d) {
  v <- VarCorr(m)$cond; tx <- attr(v$taxon, "stddev")
  c("Taxon intercept SD" = fmt_num(tx[[1]] / log(10), 3), "Taxon slope SD" = fmt_num(tx[[2]] / log(10), 4),
    "Intercept-slope correlation" = fmt_num(attr(v$taxon, "correlation")[1, 2], 2),
    "Site SD" = fmt_num(attr(v$site, "stddev")[[1]] / log(10), 3),
    "Year SD" = fmt_num(attr(v$yrf, "stddev")[[1]] / log(10), 3),
    "Series SD" = fmt_num(attr(v$series, "stddev")[[1]] / log(10), 3),
    "Year-to-year correlation" = fmt_num(attr(v$series, "correlation")[1, 2], 2),
    "Dispersion" = fmt_num(sigma(m), 0), "Observations" = fmt_num(nrow(d), 0),
    "Taxa" = fmt_num(n_distinct(d$taxon), 0), "Series" = fmt_num(n_distinct(d$series), 0))
}

# ---- projection to equal cover -----------------------------------------------------------------
# Predicted cover is summed over the two groups of each mode and extended at current rates from the
# last survey year in steps of 0.1 year; the 95% interval comes from 4,000 draws of the fixed effects.
project_parity <- function(m, g, draws = 4000, seed = 7) {
  b <- fixef(m)$cond; V <- vcov(m)$cond; y0 <- min(g$year); last <- max(g$year)
  design <- function(years) {
    nd <- expand.grid(year = years, category = levels(g$category), Reproductive_mode = levels(g$Reproductive_mode))
    nd$yearind <- nd$year - y0
    model.matrix(~ yearind * category * Reproductive_mode, nd)[, names(b)]
  }
  # Predicted cover by year (rows) and draw (columns), summed over the common and rare group of each
  # mode. Rows of the design run over years, then category, then mode.
  by_mode <- function(X, B) {
    n <- nrow(X) / 4; P <- plogis(X %*% t(B))
    list(Broadcaster = P[1:n, , drop = FALSE] + P[n + 1:n, , drop = FALSE],
         Brooder = P[2 * n + 1:n, , drop = FALSE] + P[3 * n + 1:n, , drop = FALSE])
  }
  years <- seq(last, last + 200, by = 0.1); X <- design(years)
  first_parity <- function(B) {
    t <- by_mode(X, B); over <- t$Brooder >= t$Broadcaster
    ifelse(colSums(over) == 0, NA_real_, years[max.col(t(over), ties.method = "first")])
  }
  set.seed(seed)
  B <- MASS::mvrnorm(draws, b, as.matrix(Matrix::nearPD(V)$mat)); b1 <- matrix(b, nrow = 1)
  pd <- unlist(lapply(split(seq_len(draws), ceiling(seq_len(draws) / 500)), function(i) first_parity(B[i, , drop = FALSE])))
  est <- first_parity(b1)
  # Curves for the figure, first survey year to 2080
  yc <- seq(y0, 2080, by = 0.25); Xc <- design(yc); fit <- by_mode(Xc, b1); tc <- by_mode(Xc, B)
  curves <- do.call(rbind, lapply(c("Broadcaster", "Brooder"), function(r) {
    q <- apply(tc[[r]], 1, quantile, c(0.025, 0.975))
    data.frame(year = yc, Reproductive_mode = r, cover = 100 * fit[[r]][, 1], lo = 100 * q[1, ], hi = 100 * q[2, ])
  }))
  list(last = last, parity = est, lo95 = unname(quantile(pd, 0.025, na.rm = TRUE)),
       hi95 = unname(quantile(pd, 0.975, na.rm = TRUE)),
       cover_at_parity = if (is.na(est)) NA else 100 * by_mode(X, b1)$Brooder[which.min(abs(years - est)), 1],
       curves = curves)
}

# ---- linear model of log10 group-mean cover (table S14) ----------------------------------------
fit_linear_hc3 <- function(counts) {
  d <- counts |> group_by(category, Reproductive_mode, site, year) |>
    summarise(perccover = mean(perccover, na.rm = TRUE), .groups = "drop") |> mutate(yearind = year - min(year))
  zeros <- sum(d$perccover == 0); d <- d |> filter(perccover > 0) |> mutate(perccoverLog = log10(perccover))
  m <- lm(perccoverLog ~ yearind * category * Reproductive_mode, data = d)
  ct <- lmtest::coeftest(m, vcov = sandwich::vcovHC(m, type = "HC3")); s <- summary(m)
  list(model = m,
    coef = data.frame(term = rownames(ct), estimate = ct[, 1], std.error = ct[, 2], p.value = ct[, 4], row.names = NULL),
    rows = c("Adj. R²" = fmt_num(s$adj.r.squared, 3), "RSE" = fmt_num(s$sigma, 3),
             "df" = fmt_num(df.residual(m), 0), "Observations" = fmt_num(nobs(m), 0),
             "Zero group means left out" = fmt_num(zeros, 0)))
}

# ---- common taxa: change in cover and share of group cover (table S6) --------------------------
common_taxa_change <- function(counts) {
  d <- taxon_series(counts); y0 <- min(d$year); y1 <- max(d$year)
  d |> filter(category == "Common") |> group_by(Reproductive_mode, taxon) |>
    summarise(first = mean(perccover[year <= y0 + 4]), last = mean(perccover[year >= y1 - 2]), .groups = "drop_last") |>
    mutate(change = 100 * (last / first - 1), share_first = 100 * first / sum(first), share_last = 100 * last / sum(last)) |>
    ungroup() |> arrange(Reproductive_mode, desc(first))
}

# ---- richness and diversity per site (table S10) -----------------------------------------------
# `scoped`: every coral taxon recorded in the scoped surveys (columns taxon, site, year, perccover);
# `modes`: named vector, taxon to reproductive mode.
richness_trends <- function(scoped, modes, from = -Inf) {
  d <- scoped |> group_by(year, site, taxon) |> summarise(cov = mean(as.numeric(perccover), na.rm = TRUE), .groups = "drop") |>
    filter(!is.na(cov)) |> mutate(mode = unname(modes[taxon])) |>
    group_by(year, site) |>
    summarise(richness = sum(cov > 0), broadcasters = sum(cov > 0 & mode %in% "Broadcaster"),
              brooders = sum(cov > 0 & mode %in% "Brooder"),
              shannon = { q <- cov[cov > 0] / sum(cov[cov > 0]); if (length(q) == 0) 0 else -sum(q * log(q)) }, .groups = "drop") |>
    mutate(evenness = ifelse(richness > 1, shannon / log(richness), NA_real_)) |> filter(year >= from)
  lab <- c(richness = "Taxa recorded per site", broadcasters = "Broadcasting taxa per site",
           brooders = "Brooding taxa per site", shannon = "Shannon diversity (H′)", evenness = "Pielou evenness (J′)")
  do.call(rbind, lapply(names(lab), function(v) {
    x <- d[!is.na(d[[v]]), ]; x$dec <- (x$year - 2000) / 10
    m <- lme4::lmer(as.formula(paste(v, "~ dec + (1 | site)")), data = x)
    e <- lme4::fixef(m)[["dec"]]; s <- sqrt(as.matrix(vcov(m))["dec", "dec"])
    data.frame(Measure = lab[[v]], estimate = e, lo95 = e - 1.96 * s, hi95 = e + 1.96 * s,
               p.value = 2 * pnorm(-abs(e / s)), site_years = nrow(x), sites = n_distinct(x$site),
               first = min(x$year), last = max(x$year), row.names = NULL)
  }))
}

# ---- simulated quantile residuals (fig. S1, A to D) --------------------------------------------
dharma_check <- function(m, g, n = 1000, seed = 11) {
  suppressWarnings(suppressPackageStartupMessages(library(DHARMa)))
  set.seed(seed); sim <- simulateResiduals(m, n = n)
  u <- testUniformity(sim, plot = FALSE); d <- testDispersion(sim, plot = FALSE); z <- testZeroInflation(sim, plot = FALSE)
  r <- residuals(sim); zeros <- sum(g$k == 0)
  lev <- car::leveneTest(r ~ g$grp)
  list(resid = data.frame(res = r, fit = predict(m, re.form = NA, type = "link"), year = g$year, grp = g$grp),
    ks_D = unname(u$statistic), ks_p = u$p.value, dispersion = unname(d$statistic), dispersion_p = d$p.value,
    zeros = zeros, zeros_expected = zeros / unname(z$statistic), zeros_p = z$p.value, levene_p = lev$`Pr(>F)`[1])
}
dharma_plot <- function(ch) {
  d <- ch$resid; d$rk <- rank(d$fit) / nrow(d)
  qq <- data.frame(res = sort(d$res), exp = (seq_len(nrow(d)) - 0.5) / nrow(d))
  pf <- function(x) ifelse(x < 0.001, "P < 0.001", sprintf("P = %.3f", x))
  txt <- sprintf("KS D = %.3f, %s\nDispersion %.2f, %s\nZeros %d (%.1f expected)", ch$ks_D, pf(ch$ks_p),
                 ch$dispersion, pf(ch$dispersion_p), ch$zeros, ch$zeros_expected)
  th <- theme_classic(base_size = 10)
  ref <- geom_hline(yintercept = c(0.25, 0.5, 0.75), linetype = "dashed", color = "grey60", linewidth = 0.3)
  qlines <- function(x, dfree) {
    xs <- seq(min(x), max(x), length.out = 100)
    do.call(rbind, lapply(c(0.25, 0.5, 0.75), function(t) {
      f <- quantreg::rq(res ~ splines::ns(x, df = dfree), tau = t, data = data.frame(res = d$res, x = x))
      data.frame(x = xs, y = predict(f, newdata = data.frame(x = xs)), q = as.character(t)) }))
  }
  ql <- function(x, k) geom_line(data = qlines(x, k), aes(x, y, group = q), color = "#C0392B", linewidth = 0.6)
  pt <- function(...) geom_point(size = 0.4, alpha = 0.3, color = "grey30", ...)
  yb <- scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1))
  p1 <- ggplot(qq, aes(exp, res)) + geom_abline(color = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.6) +
    annotate("text", x = 0, y = 1, label = txt, hjust = 0, vjust = 1, size = 2.8) +
    labs(title = "Uniform Q-Q", x = "Expected quantile", y = "Scaled residual") + th
  p2 <- ggplot(d, aes(rk, res)) + ref + pt() + ql(d$rk, 3) + yb +
    labs(title = "Residual vs prediction", x = "Fixed-effect prediction (rank)", y = NULL) + th
  p3 <- ggplot(d, aes(year, res)) + ref + pt(position = position_jitter(width = 0.2, height = 0, seed = 1)) + ql(d$year, 4) + yb +
    labs(title = "Residual vs year", x = "Year", y = NULL) + th
  p4 <- ggplot(d, aes(grp, res, fill = grp)) + ref + geom_boxplot(outlier.size = 0.3, linewidth = 0.3, width = 0.65) + yb +
    scale_fill_manual(values = palette_grp, guide = "none") +
    scale_x_discrete(labels = c("Common.Broadcaster" = "Common\nbroadc.", "Rare.Broadcaster" = "Rare\nbroadc.",
                                "Common.Brooder" = "Common\nbrooders", "Rare.Brooder" = "Rare\nbrooders")) +
    labs(title = "Residual by group", x = NULL, y = NULL) + th + theme(axis.text.x = element_text(size = 7))
  patchwork::wrap_plots(p1, p2, p3, p4, nrow = 1)
}

# ---- figures -----------------------------------------------------------------------------------
# Percent cover on a log-odds axis; cover below `floor` is drawn at 0
logodds_trans <- function(floor) scales::trans_new("logodds",
  transform = function(p) log10((pmax(p, floor) / 100) / (1 - pmax(p, floor) / 100)),
  inverse = function(y) 100 * 10^y / (1 + 10^y))

group_figure <- function(baseline, g, m, floor = 0.003) {
  b <- baseline |> filter(meancov > 0) |> arrange(rank) |> mutate(grp = interaction(commonness, Reproductive_mode))
  b$taxon <- factor(b$taxon, levels = rev(b$taxon))
  p1 <- ggplot(b, aes(taxon, meancov, fill = grp)) + geom_col(width = 0.8) +
    scale_fill_manual(values = palette_grp, labels = label_grp, name = NULL, drop = FALSE) + coord_flip() +
    labs(x = NULL, y = "Mean baseline cover (%)", title = "Baseline abundance") + theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.y = element_text(face = "italic", size = 7))
  pr <- predict_groups(m, g)
  facet <- function(x) factor(ifelse(x == "Brooder", "Brooders", "Broadcasters"), levels = c("Broadcasters", "Brooders"))
  g$panel <- facet(g$Reproductive_mode); pr$panel <- facet(pr$Reproductive_mode)
  p2 <- ggplot(g, aes(year, cover_pct, color = grp)) +
    geom_point(size = 0.8, alpha = 0.3, position = position_jitter(width = 0.25, height = 0, seed = 3), show.legend = FALSE) +
    geom_ribbon(data = pr, aes(year, ymin = lo, ymax = hi, fill = grp), alpha = 0.22, color = NA, inherit.aes = FALSE) +
    geom_line(data = pr, aes(year, cover), linewidth = 0.9) + facet_wrap(~ panel) +
    scale_color_manual(values = palette_grp, labels = label_grp, name = NULL, drop = FALSE) +
    scale_fill_manual(values = palette_grp, labels = label_grp, name = NULL, drop = FALSE) +
    scale_y_continuous(trans = logodds_trans(floor), breaks = c(floor, 0.01, 0.1, 1, 10), labels = c("0", "0.01", "0.1", "1", "10")) +
    labs(x = "Year", y = "Total cover of the group (%, log-odds scale)", title = "Temporal trends") +
    theme_classic(base_size = 11) + theme(legend.position = "bottom", strip.background = element_blank())
  patchwork::wrap_plots(p1, p2, widths = c(1, 1.9))
}

projection_figure <- function(proj, g, floor = 0.01) {
  o <- g |> group_by(site, year, Reproductive_mode) |> summarise(cover = 100 * sum(k) / first(N), .groups = "drop")
  med <- o |> group_by(year, Reproductive_mode) |> summarise(cover = median(cover), .groups = "drop")
  stop_at <- if (is.na(proj$parity)) 2080 else min(proj$parity, 2080)
  fit <- proj$curves |> filter(year <= proj$last); ahead <- proj$curves |> filter(year >= proj$last, year <= stop_at)
  p <- ggplot() +
    geom_ribbon(data = fit, aes(year, ymin = lo, ymax = hi, fill = Reproductive_mode), alpha = 0.22) +
    geom_ribbon(data = ahead, aes(year, ymin = lo, ymax = hi, fill = Reproductive_mode), alpha = 0.10) +
    geom_point(data = o, aes(year, cover, color = Reproductive_mode), size = 0.6, alpha = 0.28,
               position = position_jitter(width = 0.25, height = 0, seed = 3)) +
    geom_point(data = med, aes(year, cover, fill = Reproductive_mode), shape = 21, color = "white", stroke = 0.3, size = 2, show.legend = FALSE) +
    geom_line(data = fit, aes(year, cover, color = Reproductive_mode), linewidth = 0.8) +
    geom_line(data = ahead, aes(year, cover, color = Reproductive_mode), linewidth = 0.8, linetype = "22") +
    scale_color_manual(values = palette_mode, labels = c(Broadcaster = "Broadcasters", Brooder = "Brooders"), name = NULL) +
    scale_fill_manual(values = palette_mode, labels = c(Broadcaster = "Broadcasters", Brooder = "Brooders"), name = NULL) +
    scale_y_continuous(trans = logodds_trans(floor), breaks = c(floor, 0.1, 1, 10), labels = c("0", "0.1", "1", "10")) +
    labs(x = "Year", y = "Total cover (%, log-odds scale)") + theme_classic(base_size = 11) + theme(legend.position = "bottom")
  if (!is.na(proj$parity)) p <- p +
    annotate("segment", x = proj$lo95, xend = min(proj$hi95, 2080), y = proj$cover_at_parity, yend = proj$cover_at_parity) +
    annotate("point", x = proj$parity, y = proj$cover_at_parity, shape = 23, size = 3, fill = "white") +
    annotate("text", x = proj$parity + 2, y = proj$cover_at_parity * 2.2, hjust = 0, size = 3.3,
             label = sprintf("Equal cover: %.0f (%.0f to %.0f)", proj$parity, proj$lo95, proj$hi95))
  p
}

# ---- tables ------------------------------------------------------------------------------------
style_table <- function(k) kableExtra::kable_styling(k, bootstrap_options = c("striped", "hover", "condensed"), full_width = FALSE)
coef_table <- function(coefs, rows, caption, column) {
  t <- rbind(data.frame(Predictor = unname(model_terms[coefs$term]),
                        v = fmt_cell(coefs$term, coefs$estimate, coefs$std.error, coefs$p.value)),
             data.frame(Predictor = names(rows), v = unname(rows)))
  names(t)[2] <- column
  kableExtra::kbl(t, align = c("l", "r"), caption = caption) |> style_table() |>
    kableExtra::row_spec(which(coefs$p.value < 0.05), bold = TRUE)
}

# Caption text. The updated pages hold later survey years than the paper, so their captions point to the
# matching table or figure of the paper for comparison. Table S15 is the same on both versions.
caption_text <- function(fmt, ...) {
  x <- if (...length()) sprintf(fmt, ...) else fmt
  if (identical(get0("version", ifnotfound = ""), "updated")) {
    x <- gsub("\\((table S(?!15)[0-9]+|fig\\. S1|the [A-Za-z]+ column of Table 1)\\)", "(compare \\1 of the paper)", x, perl = TRUE)
  }
  x
}
