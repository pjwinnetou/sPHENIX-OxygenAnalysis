#!/bin/bash
# Re-run only JES + JER systematics (nominal Stages 1-3 already done).
# Aborts on any per-step ROOT error since ROOT exits 0 on TFile::Open failure.

set -u
set -o pipefail

ROOT_BASE=/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis
LOG=$ROOT_BASE/runlog_pp_sys_$(date +%Y%m%d_%H%M%S).log

echo "[$(date)] START JES+JER chain" | tee -a $LOG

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
  if ! abort_if_step_errored $tmplog "$cmd"; then
    rm -f $tmplog
    exit 1
  fi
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

# ============================================================
# Stage 4 — JES
# ============================================================
JES=$ROOT_BASE/Systematics/JES

run_root_pair "$JES" 'makeunfolding_baseline_jes_pp.cc("jes_up", 8)'        'makeunfolding_baseline_jes_pp.cc("jes_down", 8)'
run_root_pair "$JES" 'create_unfold_baseline_hists_jes_pp.cc("jes_up")'      'create_unfold_baseline_hists_jes_pp.cc("jes_down")'
run_root_pair "$JES" 'derive_prior_weights_jes_pp.cc("jes_up")'              'derive_prior_weights_jes_pp.cc("jes_down")'
run_root_pair "$JES" 'makeunfolding_jes_pp.cc("jes_up", 8)'                  'makeunfolding_jes_pp.cc("jes_down", 8)'
run_root_pair "$JES" 'check_unfold_iter_total_metric_jes_pp.cc("jes_up")'    'check_unfold_iter_total_metric_jes_pp.cc("jes_down")'

run_root "$JES"  "get_final_spectra_sys_jes_pp.cc()"

# ============================================================
# Stage 5 — JER
# ============================================================
JER=$ROOT_BASE/Systematics/JER

run_root_pair "$JER" 'makeunfolding_baseline_jer_pp.cc("jer_up", 0.1252, 8)' 'makeunfolding_baseline_jer_pp.cc("jer_down", 0.0869, 8)'
run_root_pair "$JER" 'create_unfold_baseline_hists_jer_pp.cc("jer_up")'       'create_unfold_baseline_hists_jer_pp.cc("jer_down")'
run_root_pair "$JER" 'derive_prior_weights_jer_pp.cc("jer_up")'               'derive_prior_weights_jer_pp.cc("jer_down")'
run_root_pair "$JER" 'makeunfolding_jer_pp.cc("jer_up", 0.1252, 8)'           'makeunfolding_jer_pp.cc("jer_down", 0.0869, 8)'
run_root_pair "$JER" 'check_unfold_iter_total_metric_jer_pp.cc("jer_up")'     'check_unfold_iter_total_metric_jer_pp.cc("jer_down")'

run_root "$JER"  "get_final_spectra_sys_jer_pp.cc()"

echo "[$(date)] FINISHED JES+JER chain (log: $LOG)" | tee -a $LOG
