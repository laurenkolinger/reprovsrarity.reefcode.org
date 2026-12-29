# reprovsrarity.reefcode.org

Companion website for the manuscript on how reproductive mode and rarity relate
to long-term coral population trajectories in the U.S. Virgin Islands. The site
reruns every analysis from raw monitoring data and publishes the code, inputs,
and figures alongside the results.

**Live site:** https://reprovsrarity.reefcode.org

> Olinger LK, Dahl AD, Feeley MW, Lasker HR, Levitan DR, Mahoney L, Smith TB,
> Edmunds PJ. Reproductive mode, but not rarity, influences population
> trajectories in Caribbean corals. In Review 2026.

This repo is one publication in the **Reef Code** family: the main analyses site
[reefcode.org](https://reefcode.org), each publication on its own subdomain, and
a shared publication template. They are built to look like one website and share
a common navigation menu.

## What the site contains

- **Overview** (`qmd/00_overview.qmd`): the study, the three coral-cover
  monitoring programs (TCRMP, VINPS, CSUN) and the octocoral program, the site
  map, the survey design, the taxa, and the statistical models.
- **Four analyses, two versions each.** Each program has an *as-published*
  version fixed to the paper, and an *updated* version that runs the same code
  over every year in the bundled files.
  Sources live in `qmd/aspublished/` and `qmd/updated/`
  (`02_tcrmp`, `03_vinps`, `04_csun`, `05_octocoral`).
- **Conclusions** (`qmd/06_interactive.qmd`): the main figures and Table 1 of
  the paper, the refits of the group model, and a shinylive app that moves the
  boundary between common and rare taxa.
- **Manuscript values** (`qmd/07_manuscript_values.qmd`): the values in the text
  of the paper, computed from the saved analysis objects.

## Repository layout

```text
qmd/                 Page sources (.qmd) rendered into the site
  aspublished/       As-published version of each program analysis
  updated/           Updated (extended year range) version of each analysis
  figures/           Figures 1 to 4, S1, and S2 of the paper
_includes/           Shared analysis modules and R functions (_analysis_*.qmd, *.R)
R/                   Scripts run outside the render (refits, app data, derived tables)
_extensions/         The shared reefcode Quarto theme
_nav.html            The two-row Reef Code menu (identical across all repos)
data/
  downloads/         Original input datasets + metadata, served for download
  collab/            Octocoral surveys and reproductive modes
  cover/             Coral cover by species and by genus
  rdata/             Saved analysis objects of each program page (.RData)
  results/           Tables S1, S2, S3, and S15
  derived/           Analysis data, coefficients, and slopes as .csv files
  app/               Precomputed fits for the app
  site/              Site master table
references.bib        Shared bibliography
science.csl           Science citation style
_quarto.yml           Project + render config
_variables.yml        Cross-site links (reefcode home, data sources, sibling pubs)
docs/                 Rendered site (GitHub Pages serves this folder)
DEPLOY.md             Publish + subdomain steps and their current status
```

## Build locally

Requirements: [Quarto](https://quarto.org) (built with 1.8.24) and R with the
packages `tidyverse`, `kableExtra`, `glmmTMB`, `DHARMa`, `lme4`, `quantreg`,
`sandwich`, `lmtest`, `car`, `MASS`, `patchwork`, `ggrepel`, `scales`, and
`jsonlite`.

```bash
quarto render                 # render the whole site into docs/
quarto preview                # render + serve with live reload
```

Quarto caches page results in `_freeze/` and tracks changes in the page files
only. After a change in `_includes/` or `data/`, delete `_freeze/qmd` before the
render.

Three scripts hold the slow steps. Run them from the repository root after the
as-published pages are rendered, then render the site again:

```bash
Rscript R/refits.R            # table S15, about 5 minutes on 8 cores
Rscript R/precompute_app.R    # fits for the app on the Conclusions page
Rscript R/derived_tables.R    # .csv files in data/derived/
```

Or serve the already-built output:

```bash
python3 -m http.server 8080 --directory docs
# then open http://127.0.0.1:8080
```

Renders are warning-free by design: `_quarto.yml` sets
`execute: { warning: false, message: false }`. Keep it that way.

## Data

The coral-cover data behind the TCRMP, VINPS, and CSUN analyses comes from the
Reef Code benthic cover section:

- Coral species cover (backs TCRMP and VINPS):
  https://reefcode.org/qmd/2_benthiccover/05_coral_species.html
- Coral genera cover (backs CSUN):
  https://reefcode.org/qmd/2_benthiccover/04_coral_genera.html

The exact input files used here, clipped to each analysis year range, plus their
metadata sidecars, are in `data/downloads/` and are downloadable from the site.

## Deploy

The site is hosted on **GitHub Pages** from the `main` branch, `/docs` folder,
at the custom domain `reprovsrarity.reefcode.org` (set via `docs/CNAME`). See
[DEPLOY.md](DEPLOY.md) for the full publish, DNS, and HTTPS steps and their
current status.

## License and attribution

This site accompanies a manuscript in review and bundles co-author data
(reproductive-mode classifications and octocoral surveys). Each GitHub release of
this repository is archived on Zenodo; the Zenodo concept DOI always resolves to
the latest release. While the manuscript is under review, the archive files are
available on request from the corresponding author, Lauren K. Olinger
(lauren.olinger@uvi.edu). Please cite the manuscript and the Zenodo archive, and
contact the authors before reusing the data.
