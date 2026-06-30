#!/bin/bash
# Re-run ONLY the pp JER systematic chain with the canonical smear values
# from Headers/jer_systematics.h:
#   kJERSmearUp   = 0.122    (kJERNominalSmear + kJERSysFractionalShift)
#   kJERSmearDown = 0.086    (kJERNominalSmear - kJERSysFractionalShift)
# Up/down tags concurrent within each step; aborts on any ROOT TFile error.

set -u
set -o pipefail

ROOT_BASE=/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis
LOG=$ROOT_BASE/runlog_pp_jer_$(date +%Y%m%d_%H%M%S).log

# Pull values straight from the canonical header so the script can't drift.
JER_HEADER=/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Headers/jer_systematics.h
JER_SMEAR_UP=$(grep -E "^constexpr.*kJERSmearUp"   "$JER_HEADER" | grep -oE "// [0-9.]+" | tr -dc '0-9.')
JER_SMEAR_DN=$(grep -E "^constexpr.*kJERSmearDown" "$JER_HEADER" | grep -oE "// [0-9.]+" | tr -dc '0-9.')
if [ -z "$JER_SMEAR_UP" ] || [ -z "$JER_SMEAR_DN" ]; then
  echo "ERROR: failed to parse kJERSmearUp/Down from $JER_HEADER"
  exit 1
fi

echo "[$(date)] START pp JER-only chain | up=$JER_SMEAR_UP  down=$JER_SMEAR_DN" | tee -a $LOG

abort_if_step_errored() {
  local step_log=$1
  local step_name=$2
  if grep -qE "Error in <|cannot open|does not exist|Segmentation|terminated by signal" "$step_log"; then
    echo "[$(date)] !! ABORT: $step_name produced ROOT-level errors:" | tee -a $LOG
    grep -E "Error in <|cannot open|does not exist|Segmentation|terminated by signal" "$step_log" | head -5 | tee -a $LOG
    return 1
  fi
  return 0
}

run_root() {
  local where=$1
  local cmd=$2
  local tmplog=$(mktemp)
  echo "[$(date)] >>> ($where) root -l -b -q $cmd" | tee -a $LOG
  (cd $where && root -l -b -q "$cmd") > $tmplog 2>&1
  cat $tmplog >> $LOG
  if ! abort_if_step_errored $tmplog "$cmd"; then rm -f $tmplog; exit 1; fi
  rm -f $tmplog
  echo "[$(date)] <<< DONE $cmd" | tee -a $LOG
}

run_root_pair() {
  local where=$1
  local cmd_a=$2
  local cmd_b=$3
  local log_a=$(mktemp)
  local log_b=$(mktemp)
  echo "[$(date)] >>> ($where) PARALLEL  A: $cmd_a   B: $cmd_b" | tee -a $LOG
  (cd $where && root -l -b -q "$cmd_a") > $log_a 2>&1 &
  local pid_a=$!
  (cd $where && root -l -b -q "$cmd_b") > $log_b 2>&1 &
  local pid_b=$!
  wait $pid_a; local exit_a=$?
  wait $pid_b; local exit_b=$?
  cat $log_a $log_b >> $LOG
  local ok=1
  abort_if_step_errored $log_a "$cmd_a" || ok=0
  abort_if_step_errored $log_b "$cmd_b" || ok=0
  rm -f $log_a $log_b
  if [ $ok -eq 0 ] || [ $exit_a -ne 0 ] || [ $exit_b -ne 0 ]; then
    echo "[$(date)] !! ABORT: parallel pair failed" | tee -a $LOG
    exit 1
  fi
  echo "[$(date)] <<< DONE parallel pair" | tee -a $LOG
}

JER=$ROOT_BASE/Systematics/JER

run_root_pair "$JER" "makeunfolding_baseline_jer_pp.cc(\"jer_up\", $JER_SMEAR_UP, 8)" "makeunfolding_baseline_jer_pp.cc(\"jer_down\", $JER_SMEAR_DN, 8)"
run_root_pair "$JER" 'create_unfold_baseline_hists_jer_pp.cc("jer_up")'                'create_unfold_baseline_hists_jer_pp.cc("jer_down")'
run_root_pair "$JER" 'derive_prior_weights_jer_pp.cc("jer_up")'                        'derive_prior_weights_jer_pp.cc("jer_down")'
run_root_pair "$JER" "makeunfolding_jer_pp.cc(\"jer_up\", $JER_SMEAR_UP, 8)"           "makeunfolding_jer_pp.cc(\"jer_down\", $JER_SMEAR_DN, 8)"
run_root_pair "$JER" 'check_unfold_iter_total_metric_jer_pp.cc("jer_up")'              'check_unfold_iter_total_metric_jer_pp.cc("jer_down")'

run_root "$JER" "get_final_spectra_sys_jer_pp.cc()"

echo "[$(date)] FINISHED pp JER-only chain (log: $LOG)" | tee -a $LOG
