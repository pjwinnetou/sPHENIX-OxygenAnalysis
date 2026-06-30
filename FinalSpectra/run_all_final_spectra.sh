#!/usr/bin/env bash
# Regenerate every final-spectra ROOT file and every PDF in FinalSpectra/.
# Run from anywhere; the script cd's into FinalSpectra/ for all ROOT calls.
#
# Order:
#   Phase 1: get_final_spectra  (all combos + iter cases + emfracgt015 special)
#   Phase 2: draw_final_spectra (same set, reads Phase-1 ROOT files)
#   Phase 3: compare_final_spectra overlays (reads Phase-1 ROOT files)
#   Phase 2 & 3 run in parallel with each other after Phase 1 finishes.

set -euo pipefail

ROOT_CMD="root -l -b -q"
BASE=/gpfs/mnt/gpfs02/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis
FS=$BASE/FinalSpectra
LOGDIR=$BASE/run_analysis_logs/final_spectra
mkdir -p "$LOGDIR"

log() { echo "[$(date '+%H:%M:%S')] $*"; }

rget() {
    # rget <label> <ptrew> <dijet> <emfrac> <emfracnoupper> <force_iter> <suffix>
    local lbl=$1 pw=$2 dj=$3 em=$4 noUp=$5 iter=$6 suf=$7
    log "START  $lbl"
    (cd "$FS" && $ROOT_CMD "get_final_spectra.cc++($pw,$dj,$em,$noUp,true,$iter,\"$suf\")" \
        2>&1) | tee "$LOGDIR/${lbl}.log"
    log "DONE   $lbl"
}

run_draw_all() {
    log "Compiling draw_final_spectra.cc..."
    (cd "$FS" && $ROOT_CMD -e '
        gROOT->ProcessLine(".L draw_final_spectra.cc+");
        // 8 main combos
        gROOT->ProcessLine("draw_final_spectra(false,false,false,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(false,false,true,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,false,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,true,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,false,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,true,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,false,false,true,-1,\"\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,true,false,true,-1,\"\")");
        // emfracgt015 special
        gROOT->ProcessLine("draw_final_spectra(false,false,false,true,true,-1,\"\")");
        // iter1case
        gROOT->ProcessLine("draw_final_spectra(false,false,false,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(false,false,true,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,false,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,true,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,false,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,true,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,false,false,true,-1,\"_iter1case\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,true,false,true,-1,\"_iter1case\")");
        // iter2case
        gROOT->ProcessLine("draw_final_spectra(false,false,false,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(false,false,true,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,false,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(false,true,true,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,false,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(true,false,true,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,false,false,true,-1,\"_iter2case\")");
        gROOT->ProcessLine("draw_final_spectra(true,true,true,false,true,-1,\"_iter2case\")");
    ' 2>&1) | tee "$LOGDIR/draw_all.log"
}

run_compare_all() {
    log "Compiling compare_final_spectra.cc..."
    (cd "$FS" && $ROOT_CMD -e '
        gROOT->ProcessLine(".L compare_final_spectra.cc+");
        gROOT->ProcessLine("get_raa_overlay(false,false)");
        gROOT->ProcessLine("get_raa_overlay(false,true)");
        gROOT->ProcessLine("get_raa_overlay(true,false)");
        gROOT->ProcessLine("get_raa_overlay(true,true)");
        gROOT->ProcessLine("get_raa_overlay_emfraccut_vs_dijet1(false)");
        gROOT->ProcessLine("get_raa_overlay_emfraccut_vs_dijet1(true)");
        gROOT->ProcessLine("get_raa_overlay_dijet1_emfraccut_vs_dijet1(false)");
        gROOT->ProcessLine("get_raa_overlay_dijet1_emfraccut_vs_dijet1(true)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all(false)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all(true)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all_fixediter(false,1)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all_fixediter(false,2)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all_fixediter(true,1)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all_fixediter(true,2)");
        gROOT->ProcessLine("get_raa_overlay_dijet_emfrac_all_ptrecoweight0_special()");
        gROOT->ProcessLine("get_spectrum_ratio_dijet(false,false)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet(false,true)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet(true,false)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet(true,true)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet_allcent(false,false)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet_allcent(false,true)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet_allcent(true,false)");
        gROOT->ProcessLine("get_spectrum_ratio_dijet_allcent(true,true)");
    ' 2>&1) | tee "$LOGDIR/compare_all.log"
}

# ── Phase 1: get_final_spectra ───────────────────────────────────────────────
log "=== Phase 1: get_final_spectra ==="

# 8 main combos (auto-selected iteration)
rget "get_dijet0_ptrew0"               false false false false -1 ""
rget "get_dijet0_emfrac_ptrew0"        false false true  false -1 ""
rget "get_dijet1_ptrew0"               false true  false false -1 ""
rget "get_dijet1_emfrac_ptrew0"        false true  true  false -1 ""
rget "get_dijet0_ptrew1"               true  false false false -1 ""
rget "get_dijet0_emfrac_ptrew1"        true  false true  false -1 ""
rget "get_dijet1_ptrew1"               true  true  false false -1 ""
rget "get_dijet1_emfrac_ptrew1"        true  true  true  false -1 ""

# Special: emfracgt015 (no-upper emfrac cut, ptrecoweight0 only)
rget "get_dijet0_emfracgt015_ptrew0"   false false false true  -1 ""

# iter1case variants (forced iter=1)
rget "get_dijet0_ptrew0_iter1case"          false false false false 1 "_iter1case"
rget "get_dijet0_emfrac_ptrew0_iter1case"   false false true  false 1 "_iter1case"
rget "get_dijet1_ptrew0_iter1case"          false true  false false 1 "_iter1case"
rget "get_dijet1_emfrac_ptrew0_iter1case"   false true  true  false 1 "_iter1case"
rget "get_dijet0_ptrew1_iter1case"          true  false false false 1 "_iter1case"
rget "get_dijet0_emfrac_ptrew1_iter1case"   true  false true  false 1 "_iter1case"
rget "get_dijet1_ptrew1_iter1case"          true  true  false false 1 "_iter1case"
rget "get_dijet1_emfrac_ptrew1_iter1case"   true  true  true  false 1 "_iter1case"

# iter2case variants (forced iter=2)
rget "get_dijet0_ptrew0_iter2case"          false false false false 2 "_iter2case"
rget "get_dijet0_emfrac_ptrew0_iter2case"   false false true  false 2 "_iter2case"
rget "get_dijet1_ptrew0_iter2case"          false true  false false 2 "_iter2case"
rget "get_dijet1_emfrac_ptrew0_iter2case"   false true  true  false 2 "_iter2case"
rget "get_dijet0_ptrew1_iter2case"          true  false false false 2 "_iter2case"
rget "get_dijet0_emfrac_ptrew1_iter2case"   true  false true  false 2 "_iter2case"
rget "get_dijet1_ptrew1_iter2case"          true  true  false false 2 "_iter2case"
rget "get_dijet1_emfrac_ptrew1_iter2case"   true  true  true  false 2 "_iter2case"

log "=== Phase 1 complete ==="

# ── Phases 2 & 3 in parallel ────────────────────────────────────────────────
log "=== Phase 2: draw_final_spectra  |  Phase 3: compare_final_spectra (parallel) ==="

(
    log "=== Phase 2: draw_final_spectra ==="
    run_draw_all
    log "=== Phase 2 complete ==="
) &
PID_DRAW=$!

(
    log "=== Phase 3: compare_final_spectra ==="
    run_compare_all
    log "=== Phase 3 complete ==="
) &
PID_CMP=$!

wait $PID_DRAW
wait $PID_CMP

log "=== All done ==="
