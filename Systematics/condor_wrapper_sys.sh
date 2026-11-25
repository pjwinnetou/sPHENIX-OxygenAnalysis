#!/bin/bash
# Generic Condor wrapper for a systematic chain.
# Args: <workdir> <chain_id>
# The chain steps are inlined per chain_id.
set -e
export USER="$(id -u -n)"
export LOGNAME=$USER
export HOME=/sphenix/u/$USER
export MYINSTALL=/sphenix/user/jpark4/sPHENIX_software/CaloTreeMaker/install

WORKDIR="$1"
CHAIN="$2"
NW=40

echo "=== host: $(hostname) date: $(date) cpus: $(nproc) ==="
echo "=== workdir: $WORKDIR chain: $CHAIN ==="

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"

cd "$WORKDIR"
STAMP() { date +%H:%M:%S; }

run() {
    local tag="$1"; shift
    echo "$(STAMP) === $tag ==="
    root -l -q -b "$@" || { echo "FAIL $tag rc=$?"; exit 10; }
}

case "$CHAIN" in
  jes_up)
    run baseline "makeunfolding_baseline_jes.cc(\"jes_up\",${NW},false)"
    run create   "create_unfold_baseline_hists_jes.cc(\"jes_up\",false)"
    run derive   "derive_prior_weights_jes.cc(\"jes_up\",false)"
    run unfold   "makeunfolding_jes.cc(\"jes_up\",${NW},false)"
    run iter     "check_unfold_iter_total_metric_jes.cc(\"jes_up\",3,8,1000,1000,20)"
    ;;
  jes_down)
    run baseline "makeunfolding_baseline_jes.cc(\"jes_down\",${NW},false)"
    run create   "create_unfold_baseline_hists_jes.cc(\"jes_down\",false)"
    run derive   "derive_prior_weights_jes.cc(\"jes_down\",false)"
    run unfold   "makeunfolding_jes.cc(\"jes_down\",${NW},false)"
    run iter     "check_unfold_iter_total_metric_jes.cc(\"jes_down\",3,8,1000,1000,20)"
    ;;
  jer_up)
    run baseline "makeunfolding_baseline_jer.cc(\"jer_up\",0.122,${NW},false)"
    run create   "create_unfold_baseline_hists_jer.cc(\"jer_up\",false)"
    run derive   "derive_prior_weights_jer.cc(\"jer_up\",false)"
    run unfold   "makeunfolding_jer.cc(\"jer_up\",0.122,${NW},false)"
    run iter     "check_unfold_iter_total_metric_jer.cc(\"jer_up\",3,8,1000,1000,20)"
    ;;
  jer_down)
    run baseline "makeunfolding_baseline_jer.cc(\"jer_down\",0.086,${NW},false)"
    run create   "create_unfold_baseline_hists_jer.cc(\"jer_down\",false)"
    run derive   "derive_prior_weights_jer.cc(\"jer_down\",false)"
    run unfold   "makeunfolding_jer.cc(\"jer_down\",0.086,${NW},false)"
    run iter     "check_unfold_iter_total_metric_jer.cc(\"jer_down\",3,8,1000,1000,20)"
    ;;
  background)
    run baseline "makeunfolding_baseline_background.cc(${NW},false)"
    run create   "create_unfold_baseline_hists_background.cc(false)"
    run derive   "derive_prior_weights_background.cc(false)"
    run unfold   "makeunfolding_background.cc(${NW},false)"
    run iter     "check_unfold_iter_total_metric_background.cc(4,9,1000,1000,20)"
    ;;
  prior)
    run derive_up   "derive_prior_weights_coherent.cc(\"up\",false)"
    run derive_down "derive_prior_weights_coherent.cc(\"down\",false)"
    run unfold_up   "makeunfolding_prior.cc(\"up\",false,false,false,false,true,${NW})"
    run unfold_down "makeunfolding_prior.cc(\"down\",false,false,false,false,true,${NW})"
    ;;
  mbdeff)
    run baseline "makeunfolding_baseline_mbdeff.cc(${NW},false)"
    run create   "create_unfold_baseline_hists_mbdeff.cc(false)"
    run derive   "derive_prior_weights_mbdeff.cc(false)"
    run unfold   "makeunfolding_mbdeff.cc(${NW},false)"
    run iter     "check_unfold_iter_total_metric_mbdeff.cc(4,9,1000,1000,20)"
    ;;
  *)
    echo "unknown chain: $CHAIN"; exit 1;;
esac

echo "$(STAMP) === all done rc=0 ==="
