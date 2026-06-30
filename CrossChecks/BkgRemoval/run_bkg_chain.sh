#!/usr/bin/env bash
set -e
log() { echo "=== $1 @ $(date) ==="; }

log "makeunfolding_baseline"
root -l -b -q 'makeunfolding_baseline.cc(false,false,false,false,true,16)'

log "create_unfold_baseline_hists"
root -l -b -q 'create_unfold_baseline_hists.cc(false,false,false,false,true)'

log "draw_unfold_baseline"
root -l -b -q 'draw_unfold_baseline.cc(false,false,false,false,true)'

log "makeunfolding"
root -l -b -q 'makeunfolding.cc(false,false,false,false,true,16)'

log "check_unfold_iter_total_metric bin3to8"
root -l -b -q 'check_unfold_iter_total_metric.cc(false,false,false,false,true,3,8)'

log "get_final_spectra"
root -l -b -q 'get_final_spectra.cc(false,false,false,false,true)'

log "draw_final_spectra"
root -l -b -q 'draw_final_spectra.cc(false,false,false,false,true)'

log "compare_spectrum_ratio_vs_nominal"
root -l -b -q 'compare_spectrum_ratio_vs_nominal.cc'

log "draw_dijet_ratio_bkgsub_comparison"
root -l -b -q 'draw_dijet_ratio_bkgsub_comparison.cc'

log "reproduce_dijet_ratio_nobkgremoved"
root -l -b -q 'reproduce_dijet_ratio_nobkgremoved.cc'

log "ALL DONE"
