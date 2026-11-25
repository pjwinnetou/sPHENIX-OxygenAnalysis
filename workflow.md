# O+O jet RAA / RCP — run order (workflow.md)

Single source of truth for the analysis run order. There is no driver script. Rewritten on 2026-09-18 after the Sep 2026 re-production; the pre-rewrite file is at `/sphenix/tg/tg01/jets/jpark4/tmp/workflow.md.before_sep2026_status`.

Repo: `/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis`. Note: PPG022 analysis note.

---

## Run policy

- Run strictly **sequentially on one login node** (sphnxuser03–08). No multi-node fan-out.
- Never use ACLiC `+`. Always `root -l -b -q 'X.C(...)'` from the macro's own directory.
- Every rerun must **recreate all of its outputs**. No load-if-exists, no reuse of an existing output file, anywhere.
- Test one item first (one chunk / one segment / a capped entry count) before a full run.
- Parallel macros use fork + `hadd -f` internally; call them with 60 workers. `export TMPDIR=/sphenix/tg/tg01/jets/jpark4/tmp`.
- Environment: `source /opt/sphenix/core/bin/sphenix_setup.sh -n` + `setup_local.sh /sphenix/user/jpark4/sPHENIX_software/CaloTreeMaker/install`.

## Scope

- Nominal: **dijet0, ptrecoweight0, emfraccut off, timeshift on** (tag `dijet0_ptrecoweight0`). Systematics and unfolding for dijet0 only. dijet1 is a cross-check (run up to Ph10).
- All six radii R = 0.3–0.8 (suffixes `r03`–`r08`) handled inside every jet macro. R = 0.4 is the main result. The pp reference is R = 0.4 only and is used for all R.

## Global analysis settings (Sep 2026)

- **Centrality:** tree `centbin` everywhere. `FindCentBin(centbin)` = centbin/20 for 0–79, else −1; `FindCentBinMC = FindCentBin`.
- **MC event weight:** `weight` (σ/N) × calo-ET smear weight × vz weight (`Corrections/weightoutput/out_weights_datamc_vzweight_dijet0.root`) × centrality weight `h_ratio_cent` (Ph6b) looked up at `centbin + 0.5`.
- **In-situ JES (data only):** per-R constants in `Headers/basicplotutils.h` — `jesNominal[7]`, `jesTotalErrLow[7]`, `jesTotalErrHigh[7]`; `ApplyOOInSituJESCorrection(pt, r_idx, variation)` = pt/response, variation +1 = nominal − errLow, −1 = nominal + errHigh. Never applied to MC. The old `funcs_insitu.root` TF1 block is commented out.
- **JER smearing (MC):** pT-dependent template `JER/jerband_smearing_templates.root` (R = 0.4 nominal / sysup / sysdown, used for all R), no smearing outside 5–80 GeV truth pT. `Headers/jersmear.h`: `jer_smear_frac`, `jer_smear_pt`, and `jer_smear_event_sys(..., ±1)` for the JER systematic. `jer_lookup.root` values are not used.
- **Trigger:** no MC trigger emulation (`trig_jet12` is not used). The data Jet12 trigger efficiency enters Ph10/10b/10c as a 1/ε event weight at the leading subtracted jet's raw calibrated pT.
- **Event cuts:** |vz| < 60 cm; MBD hit and charge<250 cuts removed.
- **Jet timing:** |t_corr| < 2 ns nominal (`kSubJetMbdTimeCut`), 1 ns for the background systematic (`kSubJetMbdTimeCutBkgSys`).
- **Normalization (current, in `Headers/basicplotutils.h`):** N_MB = L × σ_vis × 1e9 / ε_MBD × f_vz (≈ 5.55e10), 0.2 per class; T_AA from Ncoll {22.49, 12.16, 6.02, 2.92} / 42 mb; lumi 52.42 nb⁻¹ × 0.9204; A² = 256. To be replaced (see Ph15→16).

---

## Phase list

| Ph | Step | Status |
|---|---|---|
| 0 | Input trees and skims | done |
| 1 | Raw MB histograms | done |
| 2 | MB calo + MBD scales | done |
| 2b | Truth-ET smearing weight | done |
| 2c | Pileup template / fraction | done |
| 3 | MB event fraction per centrality | done |
| 4 | EMCal-fraction timing shift | done |
| 5 | Bootstrap jet histograms + drawing | done |
| 6a | vz weight | done |
| 6b | MBD charge ratio → `h_ratio_cent` | done |
| 7 | MBD efficiency | **parked** |
| 8 | Dijet vs inclusive truth-match efficiency | done |
| 9 | Background purity | done |
| TE | Trigger efficiency | done |
| 10 | Nominal data histograms + JES variants | done |
| 10b | Background-systematic data input | done |
| 10c | MBD-eff-systematic data input | done |
| 11 | Weighted MC histograms | done (QA) |
| 12 | HistMaker drawing | done (QA) |
| 13 | JER histograms | done (QA) |
| 14 | UE study | done (MBQA skipped) |
| 15 | Unfolding | done |
| 15→16 | MB event count from GL1 scalers | **to do** |
| 16 | Nominal final spectra | done with the current normalization |
| 17 | Systematics | to do |
| 18 | Final drawing with systematic bands | to do |
| 19 | dijet0 vs dijet1 comparison | to do |
| 20 | Cross-checks | to do |
| end | Reference centrality curve correction | to do |

---

## Ph0 — Inputs

- Data MB-only trees: `/sphenix/tg/tg01/jets/jpark4/Run25OO/TTrees/DATA/merged/outtree_MBOnly_merged_part01..12.root` (all MB-classified, CDB `centbin`).
- Data Jet12 skim: `Skimmer/outree_skimjet_data_trigger_jet12_merged.root` (bit 18, subtracted jets calib pT > 5, |η| < 1.1 − R, `isdijet` recomputed).
- Unskimmed non-MBOnly data trees for the trigger efficiency: `Skimmer/input_filelist_nonMBOnly.txt`.
- MC jet skim: `TTrees/MC/outree_skimjet_inclusive_merged.root` (jet5…jet50, truth-window stitched, `weight` = σ/N).
- MC MB-only tree: `.../MC/merged/outtree_MBOnly_MB_merged.root`.
- The tree maker drops events failing the MB classifier (`isMinBias` is an ABORTEVENT), so no tree has non-coincidence events. This is why Ph7 is parked.

## Ph1 — Raw MB histograms

```
HistMaker/MakeBasicHistsMB.cpp(false, 60)   # data: bit 14, |vz|<60 → histmb_isMC0.root
HistMaker/MakeBasicHistsMB.cpp(true,  60)   # MC → histmb_isMC1.root
HistMaker/Drawing/drawBasicHistsMB.C        # QA
```

## Ph2 — MB calo + MBD scales

```
Corrections/getMBScale.C    # → mb_calo_scale_fit.root (calo ×1.18), mb_mbd_scale_fit.root (MBD ×1.40)
```

## Ph2b — Truth-ET smearing weight

```
TruthETWeight/process_truth_et_weight.cc(60)   # → histograms_truth_et_weight.root
TruthETWeight/draw_truth_et_weight.cc          # → truth_et_response_fit.root (read by GetTruthSumETSmearWeight)
TruthETWeight/apply_truth_smearing.cc(60)      # → histograms_truth_smearing.root
```

## Ph2c — Pileup

```
Pileup/MakePileupTemplate.cpp    # run 82525 template, |vz|<60
Pileup/FitPileupFraction.cpp
```
The MB classifier already cuts the scaled charge at 200, so the pileup fit is on a truncated spectrum.

## Ph3 — MB event fraction per centrality

```
CrossChecks/draw_mbd_centrality_event_fraction.cc    # → mbd_centrality_event_fraction.root
```
Class fractions with tree centbin: 0.222 / 0.223 / 0.219 / 0.198 (0–20 / 20–40 / 40–60 / 60–80%).

## Ph4 — EMCal-fraction timing shift (dijet1)

```
EmfracTimingShift/drawSubjetEmcalFracTimingCorrection.C(false)   # ALWAYS re-derives subjet_emcalfrac_timing_correction_dijet1_jet12.root
EmfracTimingShift/drawSubjetEmcalFracVsTiming2D.C(false)
EmfracTimingShift/drawSubjetEmcalFracByPtCent.C(1, 0, false)
EmfracTimingShift/drawDijetSubjetMbdTimeDiff.C(0, false)
EmfracTimingShift/drawDijetSubjetTimeVsDt2D.C(0, false)
EmfracTimingShift/drawSubjetTDtCut.C(false)
```
Writes the nominal 2 ns timing-efficiency hist and the background-systematic variant. Per-R in-situ applied.

## Ph5 — Bootstrap jet histograms + drawing

```
HistMaker/MakeBasicHistsJets.cpp(false, false, true,  false, false, true, 60)   # data dijet1
HistMaker/MakeBasicHistsJets.cpp(false, false, false, false, false, true, 60)   # data dijet0
HistMaker/Drawing/drawBasicHistsJet.C(false, false, true,  false, true)
HistMaker/Drawing/drawBasicHistsJet.C(false, false, false, false, true)
```
→ `histjet_isMC0_isMB0_dijet{1,0}.root`, `plots_jets_dijet{1,0}/rXX/`. Unsubtracted-jet and per-run plots dropped.

## Ph6a — vz weight

```
Corrections/makeweighthist.cc(false, true, true,  false, false, true)   # dijet1
Corrections/makeweighthist.cc(false, true, false, false, false, true)   # dijet0
```
→ `Corrections/weightoutput/out_weights_datamc_vzweight_dijet{1,0}.root`. Single event-level weight for all R.

## Ph6b — MBD charge ratio → centrality weight

```
Corrections/compareEventQuantityJetEvents.C(60)
```
→ `Corrections/plots_jet_centrality/ratio_mbd_charge_sum.root` (`h_ratio_cent`: 1.30 @ 0, 2.12 @ 5, 1.42 @ 20, 0.98 @ 40, 0.40 @ 60, 0.30 @ 79). Data jets with in-situ; MC jets without.

## Ph7 — MBD efficiency (PARKED)

```
Corrections/dombdeff_mc.cc(false)            # dijet0
Corrections/fit_mbdeff_effall_mc.C(false)
Corrections/dombdeff.cc(true)                # data cross-check, dijet1
Corrections/fit_mbdeff_effall.C(true)
```
Not runnable on the current trees (efficiency ≡ 1 by construction). Needs a tree-maker rerun with `isMinBias` stored as a flag. Code already updated (centbin, `h_ratio_cent`, template JER, no trigger cut; `fit_mbdeff_effall.C` has no `mbdeff.root` fallback). Ph10 uses the July-14 `mbdeff_effall_fits_mc_dijet0.root`.

## Ph8 — Dijet vs inclusive truth-match efficiency

```
Corrections/comparison_dijet_eff.cc          # → comparison_dijet_eff.root
Corrections/draw_comparison_dijet_eff.C      # → comparison_dijet_eff_ratios.root (read by Ph9)
```
Truth-matched reco jets; ratio 0.73 @ 17.5 GeV → 0.98 @ 55.5 GeV, no centrality dependence.

## Ph9 — Background purity

```
BkgPurity/MakeBkgPurity.cpp(false, false, true, 60)
BkgPurity/FitBkgPurity.cpp
BkgPurity/drawBkgPurity.C
BkgPurity/draw_pt0_cent0_components.C
```
→ `bkgpurity_fit_isMB0.root`.

## TE — Trigger efficiency (before Ph10)

```
cd TriggerEfficiency && condor_submit condor.job      # MakeTriggerEfficiencyHists.cpp(chunk, nper), 1021 chunks of Skimmer/input_filelist_nonMBOnly.txt
hadd -d $TMPDIR -f trigeff_data_hists.root out/trigeff_data_chunk*.root
TriggerEfficiency/MakeTriggerEfficiencyHistsMC.cpp(60)   # → trigeff_mc_hists.root (comparison only)
TriggerEfficiency/drawTriggerEfficiency.C                # → trigger_efficiency_curves.root, plots_trigeff/
```
Denominator: MB bit 14, |vz| < 60. Numerator: + LIVE bit 18 (scaled bit 18 is prescaled). Leading jet = hardest jet in the event; event dropped from both if it fails |η| < 1.1 − R. Fit of the 0–100% subtracted curve: erf × min(1, 1 − s(x1 − pT)), binomial `TEfficiency::Fit`, 8–40 GeV. TF1 `f_trigeff_data_live_sub_all_rXX` (R = 0.4: μ = 10.19, σ = 2.36, ε(20 GeV) = 0.983).

## Ph10 — Nominal data histograms + JES variants

```
HistMaker/MakeInputDataRecoHistJet.cpp(false, true,  false, false, true, "", "", 60)   # dijet1
HistMaker/MakeInputDataRecoHistJet.cpp(false, false, false, false, true, "", "", 60)   # dijet0 (× purity)
```
→ `HistMaker/inputdatarecohist_jet_isMB0_dijet{1,0}.root`: nominal, `_jes_up` / `_jes_down` (in-situ variation ±1), 1000-replica bootstrap. Weights: 1/ε_MBD(E_lead) × 1/ε_timing(pT) × 1/ε_trigger(leading sub-jet raw calib pT); × purity for dijet0. Raw calib pT ≥ 8, |η| < 0.7 (R-dependent), |t_corr| < 2 ns.

## Ph10b / 10c — Systematic data inputs (dijet0)

```
HistMaker/MakeInputDataRecoHistJet_bkgsys.cpp(false, false, "", 60)      # → inputdatarecohist_bkgpuritysys_jet_isMB0_dijet0.root
HistMaker/MakeInputDataRecoHistJet_mbdeffsys.cpp(false, false, "", 60)   # → inputdatarecohist_mbdeffsys_jet_isMB0_dijet0.root
```
Same changes as Ph10. Own output files; rerunning them does not touch the nominal file.

## Ph11 — Weighted MC histograms (QA)

```
HistMaker/MakeBasicHistsJetsMC.cpp(false, true, true, 60)   # → histjet_MC_inclusive.root
```

## Ph12 — HistMaker drawing (QA)

```
HistMaker/Drawing/drawBasicHistsJetMC.C()    # → plots_jets_MC/rXX/
```

## Ph13 — JER histograms (QA)

```
JER/make_jer_hists.cc("../TTrees/MC/outree_skimjet_inclusive_merged.root", 60)   # → jer_hists.root
JER/draw_jer.cc()                                                                # → plots_jer/, jer_lookup.root
```

## Ph14 — UE study

```
UEStudy/make_ue_hists.cc("../Skimmer/outree_skimjet_data_trigger_jet12_merged.root", "../TTrees/MC/outree_skimjet_inclusive_merged.root", nullptr, false, 0, true, 60)
UEStudy/draw_ue_hists.cc("ue_hists.root", false, 0)
```
`UEStudy/MBQA/` skipped (old inputs; not in the note).

## Ph15 — Unfolding (dijet0, ptrecoweight0)

```
Unfolding/makeunfolding_baseline.cc(false, false, false, false, true, 60)
Unfolding/create_unfold_baseline_hists.cc(false, false, false, false, true)
Unfolding/draw_unfold_baseline.cc(false, false, false, false, true)        # prior fit → baseline_prior_weights_<tag>.root
Unfolding/makeunfolding.cc(false, false, false, false, true, 60)           # nominal response with prior weight
Unfolding/draw_unfold.cc(false, false, false, false, true)
Unfolding/check_unfold_iter_total_metric.cc(false, false, false, false, true, 4, 9, 1000, 1000, 20)
Unfolding/draw_unfold_iter_total_metric.cc("itertotal_dijet0_ptrecoweight0_bin4to9.root", "plots_unfolding_itertotal_dijet0_ptrecoweight0/bin4to9")
```
- Response: truth 11–70, reco 16–60, ΔR < 0.3 matching, template JER on reco.
- Prior: weight = (1-iteration unfolded data)/(MC truth), both unit-area, fitted with `lin_gauss` = `[0]+[1]*x+[2]*exp(-0.5*((x-[3])/[4])^2)` seeded from the histogram, applied as a truth-pT weight.
- Iteration: T_N = sqrt(Σ_i t_N(i)²) over bins 4–9 (19–60 GeV), t_N(i)² = a² + b² + c² (convergence, data Poisson toys, MC toys). First minimum; if it is at N ≥ 3, take the smallest N in {1, 2, 3} with sqrt(|T_N² − T_min²|) ≤ 0.03. Result: N = 1 everywhere.

## Ph15→16 — MB event count (TO DO)

Replace N_MB in `Headers/basicplotutils.h`:
1. Count MB (bit 14) LIVE triggers from the DST GL1 scalers (packet 14001, `lValue(bit, 1)`), per segment, times scaled/live of bit 18 for that segment, summed over exactly the Jet12-skim segments.
2. Divide by the Glauber MB efficiency.
3. Multiply by the |vz| < 60 fraction (same vertex and classifier as the trees; check it does not double-count the MBD hit requirement already in the Glauber ε).
4. 0.2 of the total per centrality class.

Reference code: `sPHENIX-Collaboration/analysis/LuminosityCounterGoodRuns` (pp: MB = bit 10, bad-segment and livetime-veto logic to be adapted). Systematics are relative and do not depend on this.

## Ph16 — Nominal final spectra

```
FinalSpectra/get_final_spectra.cc(false, false, false, false, true)   # → final_spectra_OO_dijet0_ptrecoweight0.root
FinalSpectra/draw_rcp_statonly.cc(false, true)                        # stat-only RCP plots (safe before Ph17)
```
Do not run `draw_final_spectra.cc` in the repo before Ph17: it reads `Systematics/systematics_combined_dijet0_ptrecoweight0.root`, which is still the July file. The pp reference `ppAnalysis/FinalSpectra/final_spectrum_pp.root` is still the June one.

## Ph17 — Systematics (dijet0)

Six families quad-summed by `Systematics/combine_systematics.cc(false)`: JES, JER, unfolding iteration, prior, MBD efficiency, background. Each is (var − nom)/nom against the Ph16 file, so rerun Ph16 first whenever Ph10/15 change.

```
# JES (reads the _jes_up/_jes_down hists from Ph10)
Systematics/JES/makeunfolding_baseline_jes.cc(false)
Systematics/JES/create_unfold_baseline_hists_jes.cc(false)
Systematics/JES/derive_prior_weights_jes.cc(false)
Systematics/JES/makeunfolding_jes.cc(false)
Systematics/JES/check_unfold_iter_total_metric_jes.cc(false)
Systematics/JES/get_final_spectra_sys_jes.cc(false)

# JER — must be switched to jer_smear_event_sys(..., ±1) before running
Systematics/JER/makeunfolding_baseline_jer.cc(false)
Systematics/JER/create_unfold_baseline_hists_jer.cc(false)
Systematics/JER/derive_prior_weights_jer.cc(false)
Systematics/JER/makeunfolding_jer.cc(false)
Systematics/JER/check_unfold_iter_total_metric_jer.cc(false)
Systematics/JER/get_final_spectra_sys_jer.cc(false)

# MBD efficiency (Ph10c input, nominal response and iteration)
Systematics/MBDEff/get_final_spectra_sys_mbdeff.cc(false)

# Prior (with vs without prior weighting)
Systematics/Prior/makeunfolding_prior.cc(false)
Systematics/Prior/check_unfold_iter_total_metric_prior.cc(false)
Systematics/Prior/get_final_spectra_sys_prior_unit.cc(false)

# Background (Ph10b input)
Systematics/Background/makeunfolding_baseline_background.cc()
Systematics/Background/create_unfold_baseline_hists_background.cc()
Systematics/Background/derive_prior_weights_background.cc()
Systematics/Background/makeunfolding_background.cc()
Systematics/Background/check_unfold_iter_total_metric_background.cc()
Systematics/Background/get_final_spectra_sys_background.cc()

# Unfolding iteration (selected N + 1, symmetrized)
Systematics/Unfolding/get_final_spectra_sys_unfolding.cc(false)

# Combine (after all families)
Systematics/combine_systematics.cc(false)
```
Check before running: the JES/JER/Prior/Background macros still carry their own prior fit and iteration logic; align them with the Ph15 `lin_gauss` prior and the tie-break.

## Ph18 — Final drawing

```
FinalSpectra/draw_final_spectra.cc(false, false, false, false, true)
FinalSpectra/ModelComparison/draw_rcp_with_biasfactor.cc
FinalSpectra/ModelComparison/draw_rcp_with_jewel.cc
```

## Ph19 — dijet0 vs dijet1

Needs Ph15/16 for dijet1.
```
FinalSpectra/compare_final_spectra.cc -> get_spectrum_ratio_dijet(false, false)
FinalSpectra/compare_final_spectra.cc -> get_spectrum_ratio_dijet_allcent(false, false)
```

## Ph20 — Cross-checks

```
CrossChecks/make_dijet_data_qa.cc()
CrossChecks/make_dijet_data_qa_effcorr.cc()
CrossChecks/make_emfrac_hists.cc()
CrossChecks/make_mc_sample_stack.cc()
CrossChecks/draw_dijet_raw_input_fine.cc()
CrossChecks/draw_emfrac_comparison.C()
CrossChecks/draw_emfrac_skim_extended.C()
CrossChecks/compare_jer_smearing.cc()     # updated for centbin + template, not yet run
CrossChecks/plot_caloet_vs_npart.cc()
CrossChecks/redraw_caloet_vs_npart.cc()
```
Some cross-check macros still call the single-argument in-situ function and will not compile until edited.

## End — Reference centrality curve

`/sphenix/user/jpark4/CentralityCalibration/centrality/output/centrality/data_fit_ratio_run82405.root` (`h_data_fit_ratio_bal`: flat to ~55%, 0.945 @ 60, 0.806 @ 80). Correction for the peripheral event-count inefficiency, applied at the very end. Related: Ph3 shows 60–80% holds ~10% fewer MB events than the 0.2 assumption.

---

## Invalidation — rerunning a phase requires rerunning

| Rerun | Also rerun |
|---|---|
| 4 | 9, 10, 10b, 10c, 15, 16, 17 |
| 6a / 6b | 8, 9, 10, 10b, 10c, 11, 15, 16, 17 |
| 7 | 10, 10b, 10c, 15, 16, 17 |
| 8 | 9, 10, 10b, 10c, 15, 16, 17 |
| 9 | 10, 10b, 10c, 15, 16, 17 |
| TE | 10, 10b, 10c, 15, 16, 17 |
| 10 | 15, 16, 17 |
| 10b | 17 (background) |
| 10c | 17 (MBD efficiency) |
| 15 | 16, 17 |
| 15→16 normalization | 16, 18 (systematics unaffected) |
| 16 | 17 |

Header changes (`basicplotutils.h`, `jersmear.h`, `analysiscuts.h`) invalidate every phase that includes them.

## Diagnostic checks done (R = 0.4, not part of the chain)

- `CrossChecks/InsituCheck/` — data histograms with in-situ = 1, no bootstrap, full unfolding from the baseline. RCP 0–20%/60–80% lower by ~5–7% at 15–30 GeV; does not reproduce the preliminary's falling RCP.
- `CrossChecks/JERCheck/` — nominal in-situ data, no JER in the response, full unfolding from the baseline. Unfolded yields +13–25% in every class alike; RCP unchanged within ~2%.
- Reco and unfolded spectra comparisons (Preliminary / nominal / JER only / JES only): `/sphenix/tg/tg01/jets/jpark4/tmp/spectra_compare_v2/`.
- Preliminary backup: `/sphenix/tg/tg01/jets/jpark4/Run25OO/BackupPPG22Prelim/` (no `Headers`; some macros read absolute main-repo paths).

## Known issues (not yet acted on)

- R = 0.6 0–20% prior fit is poor (χ²/ndf 51/4).
- The "|η|" label renders blank in the unfolding plots.
- `makeunfolding*.cc` do not enable the `totaltruth_et` branch (left as is).

## pp reference

Separate chain in `ppAnalysis/` (order: `ppAnalysis/run_pp_full_chain.sh`). New pp data trees (`/sphenix/user/jpark4/Analysis/pp/TTrees/Data/Jets_*`), pp data skim (`ppAnalysis/Skimmer/outtree_skimjetpp_data_trigger_jet10_merged.root`, 3,657,024 events) and pp MC skim (`TTrees/ppMC/outree_skimjet_thisana_inclusive_jet_merged.root`, 31,534,406 events) were produced Sep 16–17. The pp analysis itself is not re-run yet; open decisions: in-situ for pp, JER template, prior fit and iteration method, trigger efficiency.

## Not part of the chain

- `globalmaterial/dosimpleNBMfit{,_data}.cc` (centrality refit), `Centrality/`.
- `CrossChecks/BkgRemoval/` (built into Ph10 via the purity).
- Old `TriggerEfficiency/` May–July macros.
- `UEStudy/MBQA/`.
- `Skimmer/`, `TTrees/` (manual).
- `FinalSpectra/compare_final_spectra.cc -> get_raa_overlay*`.
