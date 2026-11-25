#!/bin/bash
export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${USER}
hostname
CHUNK=$1
NPER=$2
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
cd /sphenix/user/jpark4/Analysis/Oxygen/sPHENIX-OxygenAnalysis/TriggerEfficiency
root -l -q -b "MakeTriggerEfficiencyHists.cpp(${CHUNK},${NPER})"
echo all done
