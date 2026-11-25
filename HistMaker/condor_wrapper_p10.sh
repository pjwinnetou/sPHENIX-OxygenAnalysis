#!/bin/bash
# Condor wrapper for MakeInputDataRecoHistJet.cpp with N workers.
# Args: <isMB> <applyDijetCut> <isBkgSys> <isMbdEffSys> <isCentSplitSys> <trigger_str> <output_suffix> <nworkers>
set -e
export USER="$(id -u -n)"
export LOGNAME=$USER
export HOME=/sphenix/u/$USER
export MYINSTALL=/sphenix/user/jpark4/sPHENIX_software/CaloTreeMaker/install

echo "=== host: $(hostname) ==="
echo "=== date: $(date) ==="
echo "=== cpus: $(nproc) ==="

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"

cd /gpfs/mnt/gpfs02/sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/HistMaker
echo "=== cwd: $(pwd) ==="
echo "=== args: $@ ==="

isMB=$1; applyDijetCut=$2; isBkgSys=$3; isMbdEffSys=$4; isCentSplitSys=$5
trigger_str=$6; output_suffix=$7; nworkers=$8

root -l -q -b "MakeInputDataRecoHistJet.cpp(${isMB},${applyDijetCut},${isBkgSys},${isMbdEffSys},${isCentSplitSys},\"${trigger_str}\",\"${output_suffix}\",${nworkers})"
rc=$?
echo "=== root exit: $rc ==="
exit $rc
