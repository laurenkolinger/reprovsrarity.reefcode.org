# Brooder share of total coral cover by program and year, for the taxa in the trend analyses.
# Percent cover is summed over the taxa of each reproductive mode at each site and year, then averaged
# over sites; the share is brooder cover divided by brooder plus broadcaster cover.
suppressWarnings(suppressPackageStartupMessages({ library(dplyr); library(tidyr) }))
brooder_share <- function(envs) {
  bind_rows(lapply(names(envs), function(p) {
    envs[[p]]$cover |>
      inner_join(envs[[p]]$baseline |> select(taxon, Reproductive_mode), by = "taxon") |>
      group_by(year, site, Reproductive_mode) |> summarise(cover = sum(perccover), .groups = "drop") |>
      group_by(year, Reproductive_mode) |> summarise(cover = mean(cover), .groups = "drop") |>
      pivot_wider(names_from = Reproductive_mode, values_from = cover) |>
      mutate(program = p, share = 100 * Brooder / (Brooder + Broadcaster))
  }))
}
