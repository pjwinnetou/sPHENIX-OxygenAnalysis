Heavy-ion O+O jet workflow. This document is the single source of truth for the analysis run order — there is no driver script. Whenever the user says "re-run everything", this file is the default procedure.

## Default scope

Re-runs target the **nominal physics result only**:

```
ptrecoweight = 0,  emfraccut = 0,  dijet ∈ {0, 1}    →  2 combos
```

Nominal is **dijet0+ptrecoweight0**; dijet1 is a cross-check. Systematics are computed for **dijet0 only**. Most macros take a trailing `APPLY_TIMESHIFT_CORRECTION` boolean (default `true`); when `false`, output tags get a `_notimeshift` suffix. `TS` below = the chosen `APPLY_TIMESHIFT_CORRECTION` value.

## Parallelism policy

- Macros that expose `nworkers` / `nthreads` arguments must be called with **≥ 20** when in our chain. Current internals:
  - `Corrections/dombdeff*.cc`     → `nworkers = 32` (default)
  - `JER/make_jer_hists.cc`        → bump call site to `nthreads ≥ 20`
- Macros without internal parallelism are run **concurrently at the shell level** (dijet0/dijet1 simultaneously, etc.).
- Drawing is included in every phase below — never defer drawing to a later phase.

## Snapshot consistency — READ BEFORE PARTIAL RE-RUNS

The nominal central spectrum (`FinalSpectra/final_spectra_OO_*.root`, Phase 16) and the nominal unfolding output (`Unfolding/unfolding_output_*.root`, Phase 15) are **snapshots of the HistMaker input that existed when those phases ran**. Nothing on disk records which HistMaker snapshot the nominal was built from.

Every systematic in Phase 17 computes `(var - nom)/nom`, where `nom` comes from those snapshot files and `var` is built inline from the current HistMaker output. If the HistMaker has been refreshed since the nominal was built, the sys silently absorbs the HistMaker drift on top of the actual variation — there is no warning, no checksum, no mtime check.

**Invalidation rule — re-running any of these phases invalidates everything below it:**

| Re-run | Must also re-run |
|---|---|
| Phase 4 (`EmfracTimingShift`) | 9, 10, 10b, 10c, 15, 16, 17 |
| Phase 6 (`makeweighthist`) | 9, 10, 10b, 10c, 11, 15, 16, 17 |
| Phase 7 (`dombdeff*`, `fit_mbdeff_effall*`) | 10, 10b, 10c, 15, 16, 17 |
| Phase 8 (`comparison_dijet_eff`, `draw_comparison_dijet_eff`) | 9, 10, 10b, 10c, 15, 16, 17 |
| Phase 9 (`BkgPurity`) | 10, 10b, 10c, 15, 16, 17 |
| Phase 10 (`MakeInputDataRecoHistJet` — nominal+JES) | 15, 16, 17 |
| Phase 10b (`MakeInputDataRecoHistJet_bkgsys`) | **only Phase 17 Background sub-chain** |
| Phase 10c (`MakeInputDataRecoHistJet_mbdeffsys`) | **only Phase 17 MBDeff sub-chain** |
| Phase 11 (`MakeBasicHistsJetsMC` weighted) | 15, 16, 17 |
| Phase 13 (`JER`) | 15, 16, 17 |
| Phase 15 (nominal `Unfolding/*`) | 16, 17 |
| Phase 16 (`FinalSpectra/get_final_spectra`) | 17 |

Phases 10b and 10c write to their own dedicated files (`inputdatarecohist_bkgpuritysys_*.root` and `inputdatarecohist_mbdeffsys_*.root`) — they never touch the nominal Phase-10 file. Re-running them is **safe** with respect to nominal Unfolding/FinalSpectra; only the corresponding sys family needs to be re-derived afterward.

The "must also re-run" column is the **minimum** required for the sys numbers to be honest. Skipping any of these silently produces wrong systematics — the macros will exit cleanly with believable-looking but false numbers.

**Specifically: every macro in Phase 17 that writes `h_unc_*_up / _down` reads the Phase 16 `final_spectra_OO_*.root` as the nominal denominator.** If Phase 16 is stale relative to current Phase 10, every sys in Phase 17 is contaminated by the HistMaker delta (a 0.03% input variation reported as ~18% sys, because the nominal central was from a 2-hour-older HistMaker snapshot).

When in doubt, re-run from the earliest invalidated phase straight through Phase 18. Doing extra phases is cheap; an undetected snapshot mismatch costs hours of confusion.

## Caveats — cold-start (centrality boundaries changed)

This procedure is a **cold start**: centrality boundaries have been updated, so every per-centrality artifact on disk is invalidated and must be regenerated from scratch. There is no incremental shortcut.

- `MakeBasicHistsMB.cpp` is run with all weights stripped and no `<250` charge-sum cut, and reads data via TChain over `part1+2+3`.
- The vz/MBD weights are derived via **`makeweighthist.cc`** in Phase 6, reading the `histjet_isMC*_isMB0_dijet*.root` files produced by the bootstrap pass in Phase 5 (data + unweighted MC). This avoids the BkgPurity ↔ dijet-eff bootstrap cycle that bites if you try to derive weights through `MakeInputDataRecoHistJet → makeweighthist` on a cold start.
- `MakeInputDataRecoHistJet` (Phase 10) reads BkgPurity for dijet0, MBD-eff fits, and EmfracTimingShift output — by Phase 10 all three are on disk.
- `draw_comparison_dijet_eff.C` writes `comparison_dijet_eff_ratios.root` (BkgPurity's input). It must run **after** `comparison_dijet_eff.cc` and **before** BkgPurity.
- Centrality refit (`globalmaterial/dosimpleNBMfit{,_data}.cc`) is out of scope for this rerun — boundaries are already in place and `Headers/basicplotutils.h` is updated.
- `TruthETWeight/` is deferred — call sites of `GetTruthSumETSmearWeight` use whatever is currently on disk.

---

## Phase 1: Raw MB histograms (data TChain part1+2+3; MC)

```
HistMaker/MakeBasicHistsMB.cpp(false, 60)   # data   ||
HistMaker/MakeBasicHistsMB.cpp(true,  60)   # MC
HistMaker/Drawing/drawBasicHistsMB.C          # QA
```

## Phase 2: MB calo + MBD scales

```
Corrections/getMBScale.C    # → mb_calo_scale_fit.root, mb_mbd_scale_fit.root
```

## Phase 3: Data MB charge-sum hist for centrality fit

```
CrossChecks/draw_mbd_centrality_event_fraction.cc    # → mbd_centrality_event_fraction.root
```

## Phase 4: EmfracTimingShift  (must run before BkgPurity and MakeInputDataRecoHistJet)

Writes both the nominal timing-efficiency hist `h_efficiency_corrected_within_2ns_dijet1` and the bkg-sys-window variant `h_efficiency_corrected_bkgsys_dijet1` (named for the cut family, not a fixed value — actual cut is whatever `kSubJetMbdTimeCutBkgSys` is set to). Phase 10 consumes the `_within_2ns` hist; Phase 10b consumes `_bkgsys`.

```
EmfracTimingShift/drawSubjetEmcalFracTimingCorrection.C   ||
EmfracTimingShift/drawSubjetEmcalFracVsTiming2D.C
```

## Phase 5: Bootstrap jet histograms (data + unweighted MC)

Data macros take no weights; MC is run with `applyVZWeight=false` so it tolerates the absence of `weightoutput/out_weights_datamc_vzweight.root` on a cold start.

```
HistMaker/MakeBasicHistsJets.cpp(false, false, true,  false, false, TS)   # data dijet1   ||
HistMaker/MakeBasicHistsJets.cpp(false, false, false, false, false, TS)   # data dijet0   ||
HistMaker/MakeBasicHistsJetsMC.cpp(..., applyVZWeight=false, ...)         # MC, unweighted
```

## Phase 6: vz + MBD weights

`makeweighthist.cc` is patched to read `histjet_isMC*_isMB0_dijet*.root` from Phase 5 (instead of `inputdatarecohist_jet_isMB0_dijet*.root`, which has hard upstream deps). Drawing is internal.

`compareEventQuantityJetEvents.C` reads jet trees directly + the dijet0 vz weight from above → MBD ratio.

```
Corrections/makeweighthist.cc(false, true, true,  false, false, TS)   # dijet1 vz weight   ||
Corrections/makeweighthist.cc(false, true, false, false, false, TS)   # dijet0 vz weight
Corrections/compareEventQuantityJetEvents.C                             # → ratio_mbd_charge_sum.root
```

## Phase 7: MBD efficiency

```
Corrections/dombdeff_mc.cc(false)   # dijet0   ||
Corrections/dombdeff_mc.cc(true)    # dijet1
Corrections/fit_mbdeff_effall_mc.C(false)   ||
Corrections/fit_mbdeff_effall_mc.C(true)
# data cross-check (dijet1 only):
Corrections/dombdeff.cc(true)
Corrections/fit_mbdeff_effall.C(true)
```

## Phase 8: Reco efficiency / truth-match

`comparison_dijet_eff.cc` must finish before `draw_comparison_dijet_eff.C` because the latter writes `comparison_dijet_eff_ratios.root` that BkgPurity (Phase 9) consumes.

```
Corrections/comparison_dijet_eff.cc                       # produces comparison_dijet_eff.root
Corrections/draw_comparison_dijet_eff.C                   # produces comparison_dijet_eff_ratios.root
CrossChecks/check_truth_match_efficiency.cc               # parallel-OK with the above two
```

## Phase 9: BkgPurity  (sequential within)

```
BkgPurity/MakeBkgPurity.cpp()
BkgPurity/FitBkgPurity.cpp()
BkgPurity/drawBkgPurity.C()                ||
BkgPurity/draw_pt0_cent0_components.C()
```

## Phase 10: Jet input data histograms — NOMINAL + JES variants  (needs MBD eff + EmfracTimingShift + BkgPurity[dijet0])

Writes the nominal `h_sub_jet_pt_calib_cent_*` plus the JES-up / JES-down variants (`_jesup_` / `_jesdown_`) — JES is a pure data-side pT shift sharing the same purity / MBD-eff / timing-eff weights as nominal, so it belongs in the same producer.

**Does NOT write the BG-sys or MBDeff-sys data hists anymore** — those live in dedicated producers (Phase 10b / 10c) so re-running them cannot disturb the nominal file.

```
HistMaker/MakeInputDataRecoHistJet.cpp(false, true,  false, false, TS)   # dijet1   ||
HistMaker/MakeInputDataRecoHistJet.cpp(false, false, false, false, TS)   # dijet0 (applies BkgPurity multiplication; also writes JES variants)
```

Output: `HistMaker/inputdatarecohist_jet_isMB0_dijet{0,1}.root` — contains nominal + `_jesup_` + `_jesdown_` hists.

## Phase 10b: BG-sys data input  (dijet0 only)

Standalone producer for the bkgpuritysys data hist. Uses the same upstream as Phase 10 except multiplies by the `_bkgpuritysys` purity variant and uses the |t|<1 ns window. Writes to its own file — touching this file leaves the nominal Phase 10 file untouched.

```
HistMaker/MakeInputDataRecoHistJet_bkgsys.cpp()    # dijet0
```

Output: `HistMaker/inputdatarecohist_bkgpuritysys_jet_isMB0_dijet0.root` containing `h_sub_jet_pt_calib_bkgpuritysys_cent_{all,0,1,2,3}`.

## Phase 10c: MBDeff-sys data input  (dijet0 only)

Standalone producer for the mbdeffsys data hist. Uses the same upstream as Phase 10 except substitutes the data-derived dijet1 MBD-eff fit for the nominal MC MBD-eff. Writes to its own file.

```
HistMaker/MakeInputDataRecoHistJet_mbdeffsys.cpp()    # dijet0
```

Output: `HistMaker/inputdatarecohist_mbdeffsys_jet_isMB0_dijet0.root` containing `h_sub_jet_pt_calib_mbdeffsys_cent_{all,0,1,2,3}`.

Phases 10, 10b, 10c are independent and can run in parallel — they only share read-only upstream (BkgPurity, EmfracTimingShift, MBDeff fits).

## Phase 11: Final MC jet histograms with weights

Data jet hists from Phase 5 are unchanged and re-used. Only MC needs the weighted re-run.

```
HistMaker/MakeBasicHistsJetsMC.cpp(..., applyVZWeight=true, ...)
```

## Phase 12: HistMaker drawing  (run all 3 in parallel)

```
HistMaker/Drawing/drawBasicHistsJet.C(false, false, true,  false, TS)
HistMaker/Drawing/drawBasicHistsJet.C(false, false, false, false, TS)
HistMaker/Drawing/drawBasicHistsJetMC.C()
```

## Phase 13: JER  (make then draw)

```
JER/make_jer_hists.cc("...","jer_hists.root", nthreads=20)
# then in parallel:
JER/draw_jer.cc()
JER/draw_jer_fine.cc()
```

## Phase 14: UEStudy (nominal — runs dijet 0 & 1 internally in one shot)

```
UEStudy/make_ue_hists.cc()                                   # default args; produces ue_hists.root
UEStudy/draw_ue_hists.cc("ue_hists.root", false, 0)
```

## Phase 15: Per-combination unfolding  (2 chains: dijet=0 and dijet=1, run in parallel; each chain is internally sequential)

For `dijet ∈ {0, 1}`:

```
Unfolding/makeunfolding_baseline.cc(false, dijet, false, false, TS)
Unfolding/create_unfold_baseline_hists.cc(false, dijet, false, false, TS)
Unfolding/draw_unfold_baseline.cc(false, dijet, false, false, TS)
Unfolding/makeunfolding.cc(false, dijet, false, false, TS)
Unfolding/draw_unfold.cc(false, dijet, false, false, TS)
Unfolding/check_unfold_iter_total_metric.cc(false, dijet, false, false, TS, 3, 8)
Unfolding/draw_unfold_iter_total_metric.cc("itertotal_<tag>_bin3to8.root","plots_unfolding_itertotal_<tag>/bin3to8")
```

`draw_unfold.cc` reads the nominal `unfolding_output_<tag>.root` plus the HistMaker input data, runs the Bayes unfolding internally (iterations 1-5), and writes the nominal efficiency / purity / response / full-closure / half-closure / data-iteration PDFs to `plots_unfolding_<tag>/`. It depends only on `makeunfolding.cc`; it is independent of the iteration-metric steps.

## Phase 16: Nominal final spectra  (run both in parallel)

`get_final_spectra.cc` must complete here — it produces `final_spectra_OO_<nominal_tag>.root` which Systematics references in Phase 17. Drawing is deferred to Phase 18 because `draw_final_spectra.cc` reads the systematics bands.

For `dijet ∈ {0, 1}`:

```
FinalSpectra/get_final_spectra.cc(false, dijet, false, false, TS)
```

## Phase 17: Systematics — dijet0 only  (6 source families; all sub-chains in parallel; combine is serial at the end)

`combine_systematics.cc` quad-sums **6 registered sources** for **dijet0 only**:
**JES, JER, Unfold-iter, Prior, MBDEff, Background**.

Within each sub-chain `makeunfolding_baseline_*` MUST come before `create_unfold_baseline_hists_*` (the latter reads the former's output). Drawing is implicit: `derive_prior_weights_*` and `check_unfold_iter_total_metric_*` save PDFs to `plots_*` folders as a side-effect.

JES (dijet0 only):

Reads pre-filled `h_sub_jet_pt_calib_jes{up,down}_cent_*` from the Phase-10 nominal file — no separate data fill inside the JES macros.

```
Systematics/JES/makeunfolding_baseline_jes.cc(false)
Systematics/JES/create_unfold_baseline_hists_jes.cc(false)
Systematics/JES/derive_prior_weights_jes.cc(false)
Systematics/JES/makeunfolding_jes.cc(false)
Systematics/JES/check_unfold_iter_total_metric_jes.cc(false)
Systematics/JES/get_final_spectra_sys_jes.cc(false)
```

JER (dijet0 only):

```
Systematics/JER/makeunfolding_baseline_jer.cc(false)
Systematics/JER/create_unfold_baseline_hists_jer.cc(false)
Systematics/JER/derive_prior_weights_jer.cc(false)
Systematics/JER/makeunfolding_jer.cc(false)
Systematics/JER/check_unfold_iter_total_metric_jer.cc(false)
Systematics/JER/get_final_spectra_sys_jer.cc(false)
```

MBDEff (dijet0 only):

Requires **Phase 10c** output (`inputdatarecohist_mbdeffsys_jet_isMB0_dijet0.root`) — read explicitly from the standalone mbdeffsys file, not from the nominal Phase-10 file.

```
Systematics/MBDEff/get_final_spectra_sys_mbdeff.cc(false)
```

The MBDEff systematic is a pure data-input variation: the mbdeffsys data
hist (built by **Phase 10c** with the dijet1-data MBD-eff fit instead of
the MC fit) is unfolded with the **nominal** response, purity, efficiency,
and iteration. No per-systematic prior re-derivation — that step amplified
a ~2% data shift into ~6% RCP at mid-pT in the old chain. The five
sub-macros (`makeunfolding_baseline_mbdeff`, `create_unfold_baseline_hists_mbdeff`,
`derive_prior_weights_mbdeff`, `makeunfolding_mbdeff`,
`check_unfold_iter_total_metric_mbdeff`) and their outputs are no longer
used; left in the tree but not invoked.

Prior (dijet0 only) — UNIT variant (with-vs-without prior weighting). The
±1σ-covariance-band approach in `get_final_spectra_sys_prior.cc` was abandoned
because near-degenerate sigmoid fits (e.g. cent1 with ρ≈±0.99 between params)
make the band blow up at high pT, even when the central fits across nearby
centralities are consistent. Use the `_unit` driver instead.

```
Systematics/Prior/makeunfolding_prior.cc(false)                # produces prior_up/down + prior_unit unfolding outputs
Systematics/Prior/check_unfold_iter_total_metric_prior.cc(false)  # writes itertotal_prior_{up,down,unit}
Systematics/Prior/get_final_spectra_sys_prior_unit.cc(false)   # rel = (yield_unit - yield_nominal)/yield_nominal, ±|rel|
Systematics/Prior/draw_prior_weight_band.cc(false)             # diagnostic only
```

Background (dijet0 only):

Requires **Phase 10b** output (`inputdatarecohist_bkgpuritysys_jet_isMB0_dijet0.root`) — `makeunfolding_baseline_background.cc` and `makeunfolding_background.cc` read the bkgpuritysys data hist from the standalone Phase-10b file, not from the nominal Phase-10 file.

```
Systematics/Background/makeunfolding_baseline_background.cc()
Systematics/Background/create_unfold_baseline_hists_background.cc()
Systematics/Background/derive_prior_weights_background.cc()
Systematics/Background/makeunfolding_background.cc()
Systematics/Background/check_unfold_iter_total_metric_background.cc()
Systematics/Background/get_final_spectra_sys_background.cc()
```

Unfolding-iteration systematic (dijet0 only):

```
Systematics/Unfolding/get_final_spectra_sys_unfolding.cc(false)
```

Re-unfolds the nominal data with the nominal response at `selected_iter + 1` per centrality, symmetrizes (down = -up), and writes `(var - nom)/nom` to `Systematics/Unfolding/unfolding_systematics_dijet0_ptrecoweight0.root`.

Combine (serial, after all sub-chains finish):

```
Systematics/combine_systematics.cc(false)   # dijet0 only
```

## Phase 18: Draw final spectra  (now with systematics bands, run both in parallel)

For `dijet ∈ {0, 1}` (dijet1 inherits the dijet0 systematics band or runs without — see `draw_final_spectra.cc` for the convention):

```
FinalSpectra/draw_final_spectra.cc(false, dijet, false, false, TS)
```

Model-comparison RCP overlays (parallel with the above):

```
FinalSpectra/ModelComparison/draw_rcp_with_biasfactor.cc
FinalSpectra/ModelComparison/draw_rcp_with_jewel.cc
```

## Phase 19: Dijet0 vs dijet1 unfolded spectrum comparison  (run both in parallel)

```
FinalSpectra/compare_final_spectra.cc -> get_spectrum_ratio_dijet(false, false)
FinalSpectra/compare_final_spectra.cc -> get_spectrum_ratio_dijet_allcent(false, false)
```

RAA-overlay functions (`get_raa_overlay*`) are **not** part of the default rerun.

## Phase 20: CrossChecks  (all independent — run as many in parallel as desired)

```
CrossChecks/make_dijet_data_qa.cc()
CrossChecks/make_dijet_data_qa_effcorr.cc()
CrossChecks/make_emfrac_hists.cc()
CrossChecks/make_mc_sample_stack.cc()
CrossChecks/draw_dijet_raw_input_fine.cc()
CrossChecks/draw_emfrac_comparison.C()
CrossChecks/draw_emfrac_skim_extended.C()
CrossChecks/compare_jer_smearing.cc()
CrossChecks/plot_caloet_vs_npart.cc()
CrossChecks/redraw_caloet_vs_npart.cc()
```

---

## Not part of the default rerun

- `globalmaterial/dosimpleNBMfit{,_data}.cc` — centrality refit. Boundaries already set, `Headers/basicplotutils.h` already edited.
- `TruthETWeight/` — deferred for this rerun.
- `CrossChecks/BkgRemoval/` — bkg-removal is baked into Phase 10 (HistMaker dijet0 multiplies by BkgPurity purity).
- `Pileup/`           (MBD charge-sum templates; no jet pT dependence)
- `TriggerEfficiency/` (raw tower ntuple; not reco-jet binning)
- `Centrality/`        (CDB calibration; not part of this rerun)
- `UEStudy/MBQA/` (extra MB QA — not part of the nominal jet chain)
- `ppAnalysis/`        (separate pp chain)
- `Skimmer/`, `TTrees/` (skimming is manual; out of scope)
- `FinalSpectra/compare_final_spectra.cc -> get_raa_overlay*` (RAA overlays — not default)
