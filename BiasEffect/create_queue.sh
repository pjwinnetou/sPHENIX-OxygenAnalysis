#!/bin/bash
# Generate a condor queue list for run_macro.cc.
# Each line: <job_index> <nEvent> <acctype>
# Usage:  ./create_queue.sh
# Edit the settings below, then run.

# ----- Settings -----
NJOBS=5000          # number of jobs
NEVENTS=30000      # events per job
ACCTYPE=RHIC        # RHIC or LHC
OUTFILE=queue_v1.list
START_INDEX=0       # first jobIndex
#START_INDEX=1700000       # first jobIndex
NORM=1000000000

# ----- Generation -----
: > "$OUTFILE"
for (( i = START_INDEX; i < START_INDEX + NJOBS; i++ )); do
    echo "$i $NEVENTS $ACCTYPE" >> "$OUTFILE"
done
echo "Wrote $NJOBS lines to $OUTFILE  (job_index $START_INDEX .. $((START_INDEX + NJOBS - 1)))"
echo "Total target events: $((NJOBS * NEVENTS/NORM)) B events"
