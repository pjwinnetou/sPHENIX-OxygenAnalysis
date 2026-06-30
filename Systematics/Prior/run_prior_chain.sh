#!/bin/bash
# Coherent prior systematic chain for dijet0 and dijet1 (ptrecoweight0).
# Sequential: derive_prior_weights_coherent -> makeunfolding_prior
#             -> get_final_spectra_sys_prior -> combine_systematics.
set -e
cd /sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Systematics/Prior
LOG=run_prior_chain.log
: > "$LOG"

run() {
  echo "=================================================================" | tee -a "$LOG"
  echo ">>> $1" | tee -a "$LOG"
  echo "=================================================================" | tee -a "$LOG"
  shift
  root -l -b -q "$@" 2>&1 | tee -a "$LOG"
}

for d in false true; do
  for v in up down; do
    run "derive_prior_weights_coherent($v, dijet=$d)" "derive_prior_weights_coherent.cc(\"$v\",$d)"
    run "makeunfolding_prior($v, dijet=$d)" "makeunfolding_prior.cc+(\"$v\",false,$d)"
  done
  run "get_final_spectra_sys_prior(dijet=$d)" "get_final_spectra_sys_prior.cc+($d)"
done

cd /sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Systematics
for d in false true; do
  echo ">>> combine_systematics(dijet=$d)" | tee -a Prior/"$LOG"
  root -l -b -q "combine_systematics.cc+($d)" 2>&1 | tee -a Prior/"$LOG"
done

echo "ALL PRIOR CHAIN DONE" | tee -a Prior/"$LOG"
