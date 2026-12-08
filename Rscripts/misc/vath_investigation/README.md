# VATH investigation (C2d results, 2026-11)

The record of this folder's checks, moved here from TODO.md on 2026-12-03 (it is results,
not a to-do). Numbers are from the C2d backfill on the Level 6 subbasins.

**VATH's industry-positive result is the bird model's direct part** (OL #9, not a bug).
14C: +332k (+2.9%), mostly roads, can10 +287k and can5 +73k; 14B split (obs − cf): direct
+409k, vegetation −77k. In can10 ~93% of the gain is the step from no footprint to 10% of
the observed footprint, below the lowest survey decile; in can5 it builds up gradually. 58
of 113 species have a positive direct road part. **For the write-up: report VATH with its
split.** Everything is in `Rscripts/misc/vath_investigation/` (gitignored inputs and caches
in its `data/`). `footprint_scaling/`: 0 → observed scaling curves for RBNU, SWTH, RCKI,
OCWA, TOWA, VATH, the format going forward. `zero_footprint_surveys/`: the matched checks
below; `recovered/` holds the 2026-11-06 scratchpad scripts behind
`VATH_zero_footprint_{matched_ratio,drop_by_elevation}.csv` and `_surveys_can10.png`,
recovered from the transcript and path-fixed, not rerun (`refit_bbs.R` section 3 needs
`v5_surveys_can10_VATH_flagged.rds`, whose script was not recovered).
`bc_valley_bottoms/`: the item below.
Checked: the zero-footprint surveys (CanHF_1km = 0) do show a VATH deficit, model-free,
against their 5 nearest matched surveys (density ratio 0.54, 90% CI 0.44–0.64; 0.63 within
±100 m elevation), clearly at middle and high elevation but not below ~1,000 m, where the
model still applies its ~30% drop. Refuted: the 22 roadside BBS stops (refit without them:
+4k). Season does not differ. Anna's predicted order of the drop (can9 > can10 > can5) holds
for none of the six species.
**Pressure breakdown (2026-11-24).** Hirsh-Pearson's 12 pressure layers at each survey's
1 km cell; Z matched as before (reproduces 0.63) to D restricted by pressure, distance,
project or year. Ruled out:
- Navigable waterways: 1–6% of D are near one; D without any score 0.62; within D, near
  one vs none 0.90 (0.64–1.24).
- Roads: D with a road 0.58, without 0.62; within D, a road's 1.40 surplus is regional
  (1.03 within 25 km).
- Region: within 25 km 0.73 (0.57–0.91), within 5 km 0.55 (0.28–0.86), each equal to the
  same Z rows matched with no distance limit (0.73, 0.56).
- Year: within 3 years 0.60.
Project explains a little at most: same project 0.74 vs 0.66 for the same rows. The deficit
is against any trace of pressure, not industry: D just above the zero bin (CanHF_1km < 2,
4,004 rows, median 0.21) mostly has census population (90%) and forestry (69%), roads 15%.
CanHF_1km = 0 marks unpopulated, unharvested, roadless cells.
**Streams (2026-11-24): creek placement refuted.** BC Freshwater Atlas (1:20,000, DataBC
WFS; creeks and river centrelines, no lake/wetland skeletons or connectors). BC Z (587;
0.59 against BC D) and their 20 nearest BC lookalikes: Z sit as close to a stream as their
usual 5 (median 160 vs 158 m; within 100 m 34% vs 35%); the 5 of 20 nearest in stream
distance give 0.60 (0.48–0.73); Z hold fewer VATH in every stream-distance band (< 100 m:
9.7 vs 19.0 birds/km²). No rounded coordinates.
**Season, time of morning, sensor, observer (2026-11-24).** V5 trains on 1 June–15 July
only, −1 to 6 h after sunrise (V5 `04.Stratify.R:115-120`), so winter elevational movement
never enters. Z and their usual 5 share dates (median day 173 vs 172; 29% in 1–15 June both)
and nearly the time of morning (2.6 vs 2.3 h after sunrise). Matches in the same week 0.57,
same hour after sunrise 0.62, same sensor (ARU or human) 0.65, vs 0.63 for the same rows
otherwise: unchanged. One-figure summary of every matched check (for colleagues):
`vath_checks_figure.R` → `outputs/VATH_zero_footprint_checks.png`. The deficit is
deeper early: Z surveyed 1–15 June 0.48 (0.26–0.77; ≥ 1,000 m 0.34) vs 16 June–15 July 0.66
(0.53–0.80; ≥ 1,000 m 0.59), so later settling at Z sites may add to it, but dropping early
June moves 0.63 only to 0.66. In D, VATH density at ≥ 1,000 m rises 70% from the first half
of the window to the second (below 1,000 m 37%): upslope settling during June, which the
offsets' single date curve does not carry. Observer cannot be tested: 23% of Z have one
recorded; the 91 with a same-observer match give 0.89 (0.46–1.40) vs 0.71 (0.36–1.15) for
the same rows otherwise. Left: a real response, or weather or observers, which the data do
not show. Scripts `zero_footprint_surveys/vath_{cache,setup,pressures,local,streams,
season}.R` (V5 files read from G:; cached in `data/zero_footprint/`: stream distances
`fwa_stream_dist.rds`, V5 visit rows `visit_b1.rds`).
**Matching weights (2026-11-26).** `vath_setup.R` scales each standardized covariate by its
relative influence before squaring, so weights enter the distance squared: SCANFIprcC_5x5
carries 78% of it (30% of relative influence). Balance is good anyway: |SMD| ≤ 0.12 on all
29 and elevation (unmatched up to 1.18). Linear weights balance slightly better (one
covariate > 0.1 vs four) and give 0.70 (0.57–0.83) vs 0.63; every check uses the squared
form, so the comparisons stand. Scratch: `match_balance.R`.
**Against PR1/PR2 (2026-11-23):** the matched-survey check used each survey's own offset
and none of PR2's ten covariates, so the deficit is in the data, not the bugs; void only its
"all five footprint covariates at 0" group (72 surveys, ratio 0.37), which used the
scrambled CCNL_1km. CCNL scrambled also explains why zeroing it alone moved VATH by 0. The
water, wetland and topography covariates are not among the ten. Anna's BCR order compared
models with unequal offset damage (rows with another survey's offset: can5 99.9%, can9 26%,
can10 25%). Aligned-offset fits (32 bootstraps; OCWA, RCKI, SWTH, TOWA, VATH × can5/9/10,
~350 MB each) are on Fir, `offset_test/v5settings_matched/fits/`: the scaling curves can be
rerun on them by swapping the load path in `figure_footprint_scaling.R`.
