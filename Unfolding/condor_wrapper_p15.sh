#!/bin/bash
# Condor wrapper for full Phase 15 dijet0 chain.
set -e
export USER="$(id -u -n)"
export LOGNAME=$USER
export HOME=/sphenix/u/$USER
export MYINSTALL=/sphenix/user/jpark4/sPHENIX_software/CaloTreeMaker/install

echo "=== host: $(hostname) date: $(date) cpus: $(nproc) ==="

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"

cd /gpfs/mnt/gpfs02/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/Unfolding
NW=40

STAMP() { date +%H:%M:%S; }

echo "$(STAMP) === baseline ==="
root -l -q -b "makeunfolding_baseline.cc(false,false,false,false,true,${NW})" || { echo "baseline failed"; exit 1; }

echo "$(STAMP) === create_unfold_baseline_hists ==="
root -l -q -b "create_unfold_baseline_hists.cc(false,false,false,false,true)" || { echo "create_baseline failed"; exit 2; }

echo "$(STAMP) === makeunfolding ==="
root -l -q -b "makeunfolding.cc(false,false,false,false,true,${NW})" || { echo "makeunfolding failed"; exit 3; }

echo "$(STAMP) === check_unfold_iter_total_metric (1000/1000 toys) ==="
root -l -q -b "check_unfold_iter_total_metric.cc(false,false,false,false,true,3,8,1000,1000,20)" || { echo "iter-metric failed"; exit 4; }

echo "$(STAMP) === all done rc=0 ==="
