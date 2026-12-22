# Results tables (C2d placeholders, 2026-12-14)

These are the tables behind the manuscript's results section. The numbers are from the C2d run
(Level 6 subbasins, 2020, 113 reported species) and are placeholders until V5.1. Run each
script from the RProject root; each writes to `outputs/`.

| Script | Output | What it gives |
|---|---|---|
| `00_species.R` | (sourced) | One row per species, plus `group_table()` |
| `01_outcomes.R` | `species_change.csv` | Each species' observed and no-industry birds, and its change (birds and %) with 95% intervals, outcome and habitat group |
| | `outcomes.csv` | Species with losses, gains and no change: count, summed change (M birds, 95% interval), mean and median % change |
| `02_habitat_groups.R` | `habitat_groups.csv` | Losses, gains and net by habitat group (14D) |
| `03_age_classes.R` | `age_classes.csv` | The same by forest age class |
| | `species_age_class.csv` | Each forest species' age class, its vote share and scale |
| `04_sectors.R` (about 4 min, rasters) | `sectors.csv` | Footprint areas, and losses, gains, net, direct and vegetation parts per sector (M birds, 95% intervals) |
| | `sector_intensity.csv` | The same per km² of footprint, and the vegetation part per km² of direct footprint (`vegetation_dir`) |
| | `bcr_sector_area.csv` | Each sector's Shapley km² (and direct Shapley km²) within each Canadian BCR. A cell on a BCR boundary counts in both BCRs, as its birds do in 12C, so the BCRs sum to about 1% over the national areas |
| `05_figures.R` (after 01–04) | `figures/fig1_netting.png` | The net, and gross losses and gains summed over species, species × sector, and species × sector × part |
| | `figures/fig2_sector_intensity.png` | Gross losses, gross gains and net per sector, per km² of footprint (`shapley_km2`); rows: total, direct part, vegetation part |
| | `figures/fig3_habitat_groups.png` | The same by habitat group, as % of each group's no-industry population |
| | `figures/fig4_age_classes.png` | The same by forest age class |
| | `table_sectors.csv` | Per sector and part: footprint, and gross losses, gross gains and net in M birds (95% intervals), with an all-sectors row |
| | `figure_values.csv` | Every plotted value with its 95% interval and units |
| `06_age_sectors.R` (after 03, 04) | `age_sectors.csv` | `sector_intensity.csv` by forest age class: losses, gains, net, direct and vegetation parts per km² of footprint, and the vegetation part per km² of direct footprint, with each sector's rank within the class on both (`loss_rank`, `veg_dir_rank`). `_nopisi`: net, direct part and `vegetation_dir` without Pine Siskin, which alone carries very old's positive direct part on mines and roads |
| `07_influence.R` (after 03, 04) | `influence_cells.csv` | Leave-one-out over every reported sum (all species, habitat groups, age classes × all sectors and each sector × net, direct, vegetation): the largest contributor (`top`), the sum without it and its 95% interval, `k_flip` (species removed, largest first, before the sign flips), `against_majority` (the sum's sign differs from most species'), and a `verdict` |
| | `influence_species.csv` | Per species: the significant sums it reverses (`n_reversed`) or makes non-significant (`n_erased`) alone, and the largest shift in any class's sector ranking per km² without it |
| `08_bcr_sectors.R` (after 03, 04) | `bcr_cells.csv` | Per species, habitat group and age class × BCR × sector: net, direct and vegetation parts per km² of the sector's footprint in that BCR, with 95% intervals and sign; the vegetation part per km² of direct footprint; `eligible` (the BCR holds ≥ 5% of the species' or class's birds and ≥ 500 km² of the sector); each sector's `loss_rank` within the species (class) × BCR, and whether the first is clearly below the second (`top_clear`) |
| | `bcr_flips.csv` | Per species or class × sector × part, across its eligible BCRs: the BCRs with a significant loss and with a significant gain, the lowest and highest per km², and `flip` (both a loss and a gain) |

## Conventions

- **Birds.** Birds are 2 × males: the sexes are assumed evenly split. Change is obs − cf, so
  negative means birds lost to industry.
- **Outcome.** A species has a loss or a gain when the 95% interval of its change excludes 0;
  otherwise it has no change.
  - The C2d tables from 14C carry 90% quantiles only, so for now the 95% interval is
    mean ± 1.96 sd, using 14B's sd.
  - `00_species.R` switches to 14C's percentile intervals (`change_q025`/`_q975`) once they
    exist.
- **Group tables** (habitat, age):
  - Losses sum the species whose outcome is a loss, and gains the species whose outcome is a
    gain. Shares are of all species' losses or gains.
  - Net sums every species in the group, and its % is of the group's no-industry population.
  - Intervals on these sums treat species as independent.
- **Forest age class.** Anna's ForestAge curves set the classes: young < 40 years, mature 40–80,
  old 80–150, very old > 150. v-old/old is a preference straddling 150 years, and so is a curve
  whose peaks fall in both old and very old.
  - Classes are voted as 14D votes conifer type: S > ln 1.5; each BCR's vote is weighted by the
    species' observed 2020 birds there; local scale first, then landscape; can11 votes with
    the species' can61 label.
  - Only forest species get a class, because Anna's age availability counts forested area only.
- **Sectors.**
  - A sector's loss or gain sums the species whose change from that sector is negative or
    positive. Shares are of the sum over all sectors: −227.1 M lost and +251.5 M gained.
  - Footprint means sector > 0 and CanHF ≥ 1, inside the subbasins. Footprints overlap, so
    `footprint_share_pct` (of their union) sums to more than 100.
  - Per km², the area is land only: off V5's water mask and inside its data limit, as in 12C.
    Each cell's km² is split equally among the sectors that cover it. This is the Shapley value
    of area, and it sums to the union.
  - `_own` columns are per km² of the sector's own land footprint.
  - **Per km² of direct footprint** (`vegetation_dir`, area `direct_shapley_km2`). The vegetation
    part acts only on the direct footprint (Open Limitation #10). In a cell, it is shared equally
    among the sectors whose direct footprint covers that cell, so the direct area is split the
    same way.
    - This is the land each sector converts, and it puts the point-mapped sectors on the same
      footing as the others. Mines' and oil and gas's footprints are 92–95% influence zone, which
      dilutes them per km² of footprint.
    - Their direct area is a disc around each point, not the mapped mine or well pad.
  - For V5.1, set `subbasins` in `04_sectors.R` to the Level 5 file.
- **Figures (gross and net).**
  - Gross losses sum the negative effects, gross gains the positive ones, and the net is their
    sum. Gross depends on the unit summed: the finer the unit, the more offsetting it exposes,
    while the net stays +24.4 M (fig 1).
    - Netted per species: −216 / +240 M.
    - Per species × sector: −227 / +252 M.
    - Per species × sector × part: −271 / +296 M.
  - Each estimate is a point with its 95% interval: losses (red) left of the net (black), gains
    (blue) right of it.
  - Fig 1's "each species" points count every species by the sign of its mean. The −208.9 / +234.4 M in
    `outcomes.csv` count only the species whose 95% interval excludes 0.
  - Figs 2–4 and the table: the total row, then a row each for the direct part (the bird models'
    response to the footprint covariates) and the vegetation part (the backfill). These are the
    two parts of Open Limitation #9, and they sum to the total.
    - Sectors (fig 2, table): every row sums each species' effect of the sector, or its part, by
      sign, as in `sectors.csv`.
    - Habitat and age (figs 3–4): the total row is the tables' losses and gains (species whose
      interval excludes 0); its net also includes the no-change species. The part rows sum each
      species' part over sectors, by sign.
  - Each category is on its own relative scale, so each panel compares gross with net within a
    category instead of letting the largest category set the axis. (Cleveland: choose the scale so
    the data fill the panel.)
    - Sectors are per km² of footprint. Their totals in birds span three orders of magnitude
      (roads ±100 M, oil and gas ±1 M), so they are in `table_sectors.csv`.
    - Groups are % of the group's no-industry population, the denominator of the tables'
      `net_pct`. Their intervals are the M-bird intervals divided by that population. 14C
      instead divides each sample by its own total, which needs 14B's samples.
  - 95% intervals are ±1.96 se over independent species, from 14B's sds. There are none on figs
    3–4's part rows, fig 1's two finer units, or the table's all-sectors gross losses, gross gains
    and parts: summing one species' sectors needs their covariance, which 14B's tables do not keep.
