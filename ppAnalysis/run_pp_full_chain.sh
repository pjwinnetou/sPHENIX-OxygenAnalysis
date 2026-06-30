#!/bin/bash
# Full pp nominal + JES/JER systematics chain.
# Up/down tags within each sys step run concurrently; everything else is sequential.

set -e
set -o pipefail

ROOT_BASE=/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/ppAnalysis
LOG=$ROOT_BASE/runlog_pp_$(date +%Y%m%d_%H%M%S).log

echo "[$(date)] START full pp chain" | tee -a $LOG

run_root() {
  local where=$1
  local cmd=$2
  echo "[$(date)] >>> ($where) root -l -b -q $cmd" | tee -a $LOG
  (cd $where && root -l -b -q "$cmd") 2>&1 | tee -a $LOG
  echo "[$(date)] <<< DONE $cmd" | tee -a $LOG
}

# Run two root commands in parallel within a directory, waitpid on both,
# fail if either fails.
run_root_pair() {
  local where=$1
  local cmd_a=$2
  local cmd_b=$3
  echo "[$(date)] >>> ($where) PARALLEL  A: $cmd_a   B: $cmd_b" | tee -a $LOG
  (cd $where && root -l -b -q "$cmd_a") >> $LOG 2>&1 &
  local pid_a=$!
  (cd $where && root -l -b -q "$cmd_b") >> $LOG 2>&1 &
  local pid_b=$!
  local ok=1
  wait $pid_a || ok=0
  wait $pid_b || ok=0
  if [ $ok -eq 0 ]; then
    echo "[$(date)] !! parallel pair FAILED (A=$cmd_a / B=$cmd_b)" | tee -a $LOG
    return 1
  fi
  echo "[$(date)] <<< DONE parallel pair" | tee -a $LOG
}

# ============================================================
# Stage 1 — pp HistMaker (now writes JES-shifted data hists too)
# ============================================================
run_root "$ROOT_BASE/HistMaker"  "MakeInputDataRecoHistPP.cpp"

# ============================================================
# Stage 2 — pp Unfolding nominal
# ============================================================
run_root "$ROOT_BASE/Unfolding"  "makeunfolding_baseline_pp.cc(8)"
run_root "$ROOT_BASE/Unfolding"  "create_unfold_baseline_hists_pp.cc()"
run_root "$ROOT_BASE/Unfolding"  "draw_unfold_baseline_pp.cc()"
run_root "$ROOT_BASE/Unfolding"  "makeunfolding_pp.cc(8)"
run_root "$ROOT_BASE/Unfolding"  "check_best_iterations_pp.cc(3, 9)"
run_root "$ROOT_BASE/Unfolding"  "draw_unfold_pp.cc()"

# ============================================================
# Stage 3 — pp FinalSpectra nominal
# ============================================================
run_root "$ROOT_BASE/FinalSpectra"  "get_final_spectra.cc()"
run_root "$ROOT_BASE/FinalSpectra"  "compare_pp_reference.cc()"

# ============================================================
# Stage 4 — JES systematics (up & down concurrent per step)
# ============================================================
JES=$ROOT_BASE/Systematics/JES

run_root_pair "$JES" 'makeunfolding_baseline_jes_pp.cc("jes_up", 8)'        'makeunfolding_baseline_jes_pp.cc("jes_down", 8)'
run_root_pair "$JES" 'create_unfold_baseline_hists_jes_pp.cc("jes_up")'      'create_unfold_baseline_hists_jes_pp.cc("jes_down")'
run_root_pair "$JES" 'derive_prior_weights_jes_pp.cc("jes_up")'              'derive_prior_weights_jes_pp.cc("jes_down")'
run_root_pair "$JES" 'makeunfolding_jes_pp.cc("jes_up", 8)'                  'makeunfolding_jes_pp.cc("jes_down", 8)'
run_root_pair "$JES" 'check_unfold_iter_total_metric_jes_pp.cc("jes_up")'    'check_unfold_iter_total_metric_jes_pp.cc("jes_down")'

run_root "$JES"  "get_final_spectra_sys_jes_pp.cc()"

# ============================================================
# Stage 5 — JER systematics (up & down concurrent per step)
# ============================================================
JER=$ROOT_BASE/Systematics/JER

run_root_pair "$JER" 'makeunfolding_baseline_jer_pp.cc("jer_up", 0.1252, 8)' 'makeunfolding_baseline_jer_pp.cc("jer_down", 0.0869, 8)'
run_root_pair "$JER" 'create_unfold_baseline_hists_jer_pp.cc("jer_up")'       'create_unfold_baseline_hists_jer_pp.cc("jer_down")'
run_root_pair "$JER" 'derive_prior_weights_jer_pp.cc("jer_up")'               'derive_prior_weights_jer_pp.cc("jer_down")'
run_root_pair "$JER" 'makeunfolding_jer_pp.cc("jer_up", 0.1252, 8)'           'makeunfolding_jer_pp.cc("jer_down", 0.0869, 8)'
run_root_pair "$JER" 'check_unfold_iter_total_metric_jer_pp.cc("jer_up")'     'check_unfold_iter_total_metric_jer_pp.cc("jer_down")'

run_root "$JER"  "get_final_spectra_sys_jer_pp.cc()"

echo "[$(date)] FINISHED full pp chain (log: $LOG)" | tee -a $LOG
