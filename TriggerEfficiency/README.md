# TriggerEfficiency

Data-driven Jet12 trigger turn-on (and the MC emulation for comparison).

1. Data (condor, one job per 30 files of `../Skimmer/input_filelist_nonMBOnly.txt`):
   `python3 -c "print(*range(1021), sep='\n')" > queue.list` (adjust to the file count), then `condor_submit condor.job`.
   Each job runs `MakeTriggerEfficiencyHists.cpp(chunk, 30)` -> `out/trigeff_data_chunk%05d.root`.
   Denominator: MB-triggered events (ScaledTriggerBit[14]), |vz| < 60 cm, leading jet |eta| < 1.1 - R.
   Numerator: LiveTriggerBit[18] (Jet12 before prescale). ScaledTriggerBit[18] stored for reference.
   Merge: `hadd -d $TMPDIR -f trigeff_data_hists.root out/trigeff_data_chunk*.root`
2. MC: `root -l -b -q 'MakeTriggerEfficiencyHistsMC.cpp(60)'` -> `trigeff_mc_hists.root` (trig_jet12 emulation, MC skim).
3. Draw: `root -l -b -q drawTriggerEfficiency.C` -> `trigger_efficiency_curves.root`, `plots_trigeff/`.
