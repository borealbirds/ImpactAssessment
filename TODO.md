# TODO (last updated 2026-12-08)

> **Where we are.** The December rerun: a new backfill, then new density predictions, for 2020
> and the 113 species of `Rscripts/species_113.txt` (the code stays open to other years and
> species). The full backfill (step 6) is running. Until the rerun lands, the manuscript (*Conservation
> Letters*; limits in CLAUDE.md) quotes the C2d results: the local `sector_effects/` CSVs,
> summarised in `git show 934faa7:TODO.md` ("Results"). Log small new problems under Loose ends.
> `writing/` is private (never commit or push it); `rds_files/` and `sector_effects*/` CSVs stay
> local.
>
> Full records of finished work: `git show 934faa7:TODO.md` (to 2026-11-18, with the full PR1,
> PR2 and BC valley-bottom numbers), `30bf904` (to 2026-11-12: the pre-2020 runs and their
> deletion, Figure 1, 17, the VATH and BART-mixing investigations), `f4b0c36` (to 2026-10-20),
> `c91a863` (to 2026-10-13), `e619087` (to 2026-10-04), `3fcef6d` (to 2026-09-28). The
> pre-cleanup CLAUDE.md: `git show 30bf904:CLAUDE.md`.

## December rerun (workstream E: 2020, 113 species)

The design is in CLAUDE.md. Done: 04 and 05 for Level 5 (299 subbasins, 33 merged), 06's 2020
mosaic (job 8412973), code staged, the pilot (job 8412974, 11 subbasins; it set 07's tiers). On
Fir the Level 6 mosaic is kept as `covariates_mosaiced_2020_lev06.tif`; the pre-2020 mosaics
there are still cut to Level 6.

For the write-up (not recomputable from the outputs):
- 16 distinct BART draws per bootstrap instead of 100 with replacement: the all-sector mean
  moved 0.08–0.18% of the impact (CAWA, OVEN); ~64 → ~25 core-hours.
- BART chains do not mix (pilot): median pixel R-hat 1.25 at n < 2k to 1.90 at 30k–100k, none
  under 1.1. The 4 chains' subbasin-mean backfills differ by a median 1–6% of the mean (q90
  5–19%), which is inside the reported intervals because 12F pools the chains. Longer runs do
  not fix it (November: `git show 30bf904:TODO.md`, Loose ends). Accepted.

Steps:
- [x] 5b. C2d outputs moved aside on Fir (2026-12-08): `bart_models/2020_lev06_c2d`,
      `bart_models_mosaics/2020_lev06_c2d`, `logs/lev06_c2d/`.
- [ ] 6. **Running** since 2026-12-08: 07 job 9295379 (252 small, 24G / 12 h, 30 at a time) and
      9295381 (47 big, 48G / 72 h); 11 job 9295383 (32G) and 9295384 (128G, can11/12/13/61),
      after both 07s. Biggest subbasins take ~25 h. Then grep the logs for "Error in subbasin",
      `sacct` for OOM/TIMEOUT, and check 11 built all 19 BCR mosaics.
- [ ] 7. Local: pull each subbasin's `metrics.rds` and `confusion.rds`; 10A, 10B; 10C on the new
      mosaic (pull it: 1.83 GB), then stage `extrapolation_flags.csv`.
- [ ] 8. Move `density_tables/` aside; 12D/12H for the 113 species (`run_species_batches.sh`:
      smoke, plan, waves); `bash 14B_sector_attribution.sh <last 12H job>`. 12A and 12C outputs
      stand (they do not depend on the backfill).
- [ ] 9. Pull and check the results; rebuild the manuscript's numbers and the supplementary
      results: `writing/supp_results_docx.R` (map, then the BCR sector table from
      `results_bcr.csv`; ~28 min), pasted into the Google Doc "Supp. Mat. for: Declining boreal
      birds" after the Supplementary Methods, replacing the 138-species tables (the Drive
      connector cannot edit the Doc's body).
- [ ] 10. Once Level 5 stands, delete `data/raw_data/hydrobasins/` (1.2 GB, read only by 04;
      until then it holds the Level 6 children needed to split an oversized Level 5 basin) and
      mark it deleted in CLAUDE.md's data tree. Also the local test outputs
      `bart_models_dec_test/` and `bart_models_pilot/`.

## Open before the write-up

- [ ] **Ecological check of the farmland BCRs (can11–13).** Forest species have 2–6× more birds
      on the all-sector footprint without industry than with it (C2d: OVEN can11 4.9, CAWA
      can13 4.3, OSFL can13 5.9). Accepted for the all-species run (user, 2026-10-13), to be
      handled here. The user rejected a kNN hot-deck backfill ("a new method on top of BART that
      is a bit arbitrary").
- [ ] **Two upstream V5 defects (PR1, PR2), reported; Elly is fixing both in V5.1, expected
      ~February 2027.** PR1: `03:826-832` reorders `visit` but not `offsets`, so 56.4% of
      Canadian training rows carry another survey's offset (13 of 19 BCRs; fix at `04:364`).
      Refits with matched offsets move observed populations −5.7% to +11.0% (6 species in can5
      and can81); the effect on obs − cf is untested. PR2: ten GEE point layers (8 ERA,
      CCNL_1km, MODISLCC_1km) are `cbind()`ed onto surveys out of year order (`03:770`); they
      carry a median 10.7% of relative influence; the effect on predictions is unmeasured.
      Reproducers in `Rscripts/misc/v5_upstream/` (`PR1_visit_mismatch_test.R`,
      `PR2_covariate_mismatch.R`); refit CSVs in `cluster_logs/pr1/`; Fir keeps the fits
      (`offset_test/`).
- [ ] **BC valley bottoms: is the backfill too thin where training land is high?** BC's direct
      footprint sits below its training land (median 848 m vs 1,175 m). Backfilled vegetation
      vs intact land in the same 100 m band, both at footprint 0: VATH −23%, TOWA −9.5%, the
      other four species +4 to +11%. A what-if, not a correction. **Next:** compare backfilled
      canopy height, closure and conifer share with intact land at the same elevation, on the
      rerun's BART mosaics (Fir). Record and scripts: `Rscripts/misc/vath_investigation/`.
- [ ] **Limitations sentence on the 2020-only decision.** BAM's minutes: the year models
      "underestimate the magnitude of both positive and negative trends". If that is attenuated
      habitat responses (BRT shrinkage, 1 km covariate error), our counterfactual differences are
      attenuated too, so the industry effects are conservative; attenuation from drivers outside
      the covariates cancels in a one-year obs − cf contrast.
- [ ] **Present the vegetation and direct parts separately, in the manuscript and impactexploreR**
      (decided 2026-12-03; after the rerun). The total change maps read as "disturbance is good
      for old-forest species" (VATH, SWTH); that gain is the direct part (`d0 − obs`), almost all
      of it the jump from 0 to any footprint (`misc/vath_investigation/footprint_scaling/`). Lead
      with the vegetation part (`bf − d0`); report the direct part beside it as the models'
      association with footprint, not a benefit of industry. 14B already splits both; 18's maps
      and 20's export need a per-part version. Rejected: masking pixels inside the observed 95%
      CI, and a per-species "optimal disturbance" counterfactual.
- [ ] **Report the protected-species net beside the all-species net (user to decide).** 13 of the
      113 are outside the Migratory Birds Convention Act (RUGR, SOGR, WITU, AMCR, BBMA, BLJA,
      CAJA, CORA, BHCO, BRBL, COGR, HOSP, ROPI), so ECCC's proposed incidental-take credits would
      not count them. C2d: all 113 +12.2 M, the 100 protected −26.8 M (vegetation −66.9, direct
      +40.0); unprotected species take 42.5 of the 89.6 M non-forest gain. Needs a subset sum
      with per-sample intervals in 14B/14C and a flag in the species figures; the draft
      introduction's last sentence relies on "about half".

## Loose ends

- [ ] **impactexploreR still shows 1995–2020** (user's choice). To make it 2020-only, change 20's
      `years` (it stops without the deleted pre-2020 CSVs) and hide the app's year slider.
- [ ] **Anna's extreme densities do not reach our tables** (we apply V5's truncation to obs, d0
      and bf). Anna and Diana drop CLSW can14, LISP can14, WAVI can5 and the irruptives PISI,
      EVGR, PIGR, WWCR, RECR, all `include = TRUE` in 14D. To drop pairs, add them to 14B's
      `withheld_models`.
- [ ] **BART and kNN differ where training land is thin or far** (C2d, Level 6 numbering: BOBO
      can13 subbasin 98; GRSP can11 subbasins 55, 60). Same direction, no coding defect: report
      as method sensitivity with 10C's flags.
- [ ] **Forestry is only partly "held at its 2020 state"** (Diana, 2026-12-04). 03's mask uses
      the cumulative score, which includes `forestry_harvest`, so heavily cut cells are left out
      of BART training, but forestry is not one of the 8 sectors. The backfill is therefore
      learned from the less-cut land, which likely makes forest-bird losses look larger. To size
      it: the share of training-eligible land each subbasin loses to forestry alone (needs
      raw_300m/ again). Fix if it matters: 03's mask from the score minus `forestry_harvest`.

## Species lists

- `Rscripts/species_113.txt`: the 113 reported species (14D's `include`), the December rerun's
  list and `run_species_batches.sh`'s default.
- `Rscripts/species_todo.txt`: 14D's 146 candidates. Left out: DEJU, DOWO, EUST, FOSP (no 2020
  `07_predictions` on Fir), ROSA (no Canadian models).
- 12H needs ~0.027 GB per per-BCR file (at 3,200 samples; less at 512), so its 32G holds a wave
  of ~1,000.

## Staging discipline: read before any cluster run

Stage the entry point's whole **`source()` closure**, data files included, and checksum-sync all
of it (a 0-byte transfer proves equality). Unedited files have been stale on Fir four times.

- Never restage an `.R` file while a job running it is active (Rscript rereads its file at the
  end; Globus rewrites it in place).
- `.sh` files must be LF: `tr -dc '\r' < f | wc -c` must print 0.
- Globus refuses sources outside the local endpoint's root: stage from inside the repo.
- Before staging a 12F change, run `Rscript Rscripts/misc/harnesses/verify_12f_can60_local.R` (~4 min, on
  Fir's CAWA can60 inputs in `cluster_logs/localtest/` and `cluster_logs/smoke7/`). Its baseline
  predates C2f and the 16 draws, so its check (1) fails by design: compare the new 12F against
  the previous 12F on the same inputs, tables and arrays `identical()` unless predictions changed
  on purpose (Fir vs Windows: ~3e-16 relative). Its check (2), the direct part, must pass.
- Closures (gpkg = `data/raw_data/hydrobasins_masked_merged_subset.gpkg`, read by 06, 07, 11,
  12D and 14B): 06 = `06` `.R`+`.sh`, `CAfire/CAfire_{year}_masked.tif`,
  `isric_soil/isric_soil_covariates_masked.tif`, gpkg.
  07/11 = `07` `.R`+`.sh`, `08A`, `08B_*`, `09_collect_metrics.R`, `11` `.R`+`.sh`, gpkg.
  12D/12H = `12D` `.R`+`.sh`, `12E`, `12F`, `12G` `.R`+`.cpp`, `12H` `.R`+`.sh`, gpkg.
  12A = `12A` `.R`+`.sh`, `12B`. 12C = `12C` `.R`+`.sh`.
  14B = `14B` `.R`+`.sh`, `14C`, `18` `.R`+`.sh`, `12E`, gpkg, `data/raw_data/species_names.csv`,
  `data/raw_data/ModelReleaseDecisions.xlsx`, `data/derived_data/rds_files/extrapolation_flags.csv`.

## Globus from this laptop

- Write filters as `--opt=value` (`"--include=slurm-<id>_*.out" "--exclude=*"`): a bare `*` is
  glob-expanded on Windows. Filters do not keep subdirectories out of a recursive pull, and
  `--include=subbasin_*` also matches every file named `subbasin_*` (the backfill tifs).
- From Git Bash, a Fir path as its own argument (`globus ls`, `globus rename`) needs
  `MSYS_NO_PATHCONV=1`.
- Stuck ACTIVE with `GC_NOT_CONNECTED`: start
  `C:\Program Files (x86)\Globus Connect Personal\bin\globus_connect_personal.exe`.
- A log still being written fails checksum verification: pass `--no-verify-checksum`.
- Globus Connect Personal cannot read Claude's scratchpad under `AppData`: stage from the project.
- Re-login: `globus session update computecanada.ca --no-local-server` in a PowerShell window.
- Listing a directory of thousands of files (Fir `logs/`) can time out; retry. During a Fir
  outage every call to Fir's endpoint hangs: wrap calls in `timeout`.
- Fir's `sacct -S/-E` times are Pacific (Globus listings are UTC). Logs land in `Rscripts/` on
  Fir. Job IDs wrapped in 2026-10 (ceiling 67,043,328): pull logs by the IDs sbatch printed. A
  filter's `[3-9]` is not a numeric range.
- The laptop's C: drive is 236 GB and has filled before: check `Get-PSDrive C` before a large pull.

## Workstream codes

Code comments and logs name finished work by these codes (records in the `git show` snapshots
above): **A** CAfire fix (Fix A, Fix B; OL #5); **B** V5 packaging conformance (gates G1–G4);
**C1** the 12D rework (identity gate, C++ tree walk, per-bootstrap reduction); **C2a** per-sample
Shapley sums; **C2b** 100 BART draws with replacement; **C2c** 10C as area of applicability;
**C2d** modelled blanks, no water class, drawn land-cover classes (the production backfill);
**C2e** footprint covariates at 0 (OL #9); **C2f** two masks per sector (OL #10); **C3** no-q99
sensitivity; **C4** low-density floor (`DENS_MIN`); **C5** pixel-level change maps; **E** the
December 2026 rerun (Level 5 subbasins, `dbarts`, PSIS-LOO, 16 distinct BART draws per
bootstrap). **PR1** / **PR2**: the two upstream V5 defects above (offsets, covariates).

V5 renumbered its scripts in `f082866` (`10.Package` → `10.Truncate` + `11.Package`, and so on);
`06_bootstraps` and `07_predictions`, the only V5 outputs we read, were not renamed.
