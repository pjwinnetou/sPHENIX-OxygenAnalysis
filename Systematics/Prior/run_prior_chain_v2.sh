#!/bin/bash
# Coherent prior systematics chain, NO ACLiC, 16 workers for makeunfolding_prior.
# The prior fits are coherent +/-1 sigma shifts of the nominal prior-ratio points.
# Final spectra use nominal iterations, so no prior-specific iteration scan is needed.
set -e
cd /sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Systematics/Prior

LOGDIR=/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/run_analysis_logs
ts=$(date +%Y%m%d_%H%M%S)

run() {
  local label="$1"; shift
  local log="$1"; shift
  echo "==== $(date) $label ===="
  root -l -b -q "$@" >"$log" 2>&1
  local rc=$?
  echo "$label rc=$rc log=$log"
  return $rc
}

# Phase A: coherent prior refits
for d in 0 1; do
  for v in up down; do
    dflag=$([ $d = 0 ] && echo false || echo true)
    run "derive_prior_weights_coherent $v d$d" \
        "$LOGDIR/p12_prior_${v}_d${d}_derive_${ts}.log" \
        "derive_prior_weights_coherent.cc(\"$v\",$dflag)"
  done
done

# Phase B: makeunfolding_prior (serial, 16 workers each)
for d in 0 1; do
  for v in up down; do
    dflag=$([ $d = 0 ] && echo false || echo true)
    run "makeunfolding_prior $v d$d" \
        "$LOGDIR/p12_prior_${v}_d${d}_make_${ts}.log" \
        "makeunfolding_prior.cc(\"$v\",false,$dflag,false,false,true,16)"
  done
done

# Phase C: get_final_spectra_sys_prior (dijet0 & dijet1 in parallel)
pids=()
for d in 0 1; do
  dflag=$([ $d = 0 ] && echo false || echo true)
  root -l -b -q "get_final_spectra_sys_prior.cc($dflag)" \
    >"$LOGDIR/p12_prior_d${d}_get_${ts}.log" 2>&1 &
  pids+=($!)
done
for pid in "${pids[@]}"; do wait $pid || echo "get pid $pid failed"; done

echo "ALL PRIOR CHAIN DONE $(date)"
