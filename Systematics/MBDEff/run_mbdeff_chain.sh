#!/usr/bin/env bash
set -euo pipefail

dijet="${1:-0}"

root -l -b -q "make_inputdatarecohist_mbdeff.cc+(${dijet})"
root -l -b -q "makeunfolding_baseline_mbdeff.cc+(32,${dijet})"
root -l -b -q "create_unfold_baseline_hists_mbdeff.cc+(${dijet})"
root -l -b -q "derive_prior_weights_mbdeff.cc+(${dijet})"
root -l -b -q "makeunfolding_mbdeff.cc+(32,${dijet})"
root -l -b -q "check_unfold_iter_total_metric_mbdeff.cc+(4,10,1000,1000,20,12345,${dijet})"
root -l -b -q "get_final_spectra_sys_mbdeff.cc+(${dijet})"
