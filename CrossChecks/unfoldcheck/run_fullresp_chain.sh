#!/usr/bin/env bash
set -euo pipefail

root -l -b -q 'makeunfolding_baseline.cc++(false,false,false,false,true,32)'
root -l -b -q 'create_unfold_baseline_hists.cc++(false,false,false,false,true)'
root -l -b -q 'draw_unfold_baseline.cc++(false,false,false,false,true)'
root -l -b -q 'makeunfolding.cc++(false,false,false,false,true,32)'
root -l -b -q 'draw_unfold.cc++(false,false,false,false,true)'
root -l -b -q 'check_unfold_iter_total_metric.cc++(false,false,false,false,true,3,9,1000,1000,20,-1,12345)'
root -l -b -q 'draw_unfold_iter_total_metric.cc++("itertotal_dijet0_ptrecoweight0_fullresp_bin3to9.root","plots_unfolding_itertotal_dijet0_ptrecoweight0_fullresp/bin3to9")'
root -l -b -q 'get_final_spectra.cc++(false,false,false,false,true,-1,"")'
root -l -b -q 'compare_spectrum_ratio_vs_nominal.cc++()'
