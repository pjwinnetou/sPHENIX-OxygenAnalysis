# Toy Unfold Debug

This directory contains a standalone ROOT toy for diagnosing whether the
high-`pT` rise seen in an unfolding-iteration overlay can be produced by the
same ingredients used in the analysis: a steep truth spectrum, detector
smearing, a response matrix, low-stat reco pseudo-data, and iterative Bayesian
unfolding.

The goal is not to tune a realistic physics model. The goal is to make the
analysis chain small enough to inspect while preserving the part of the logic
that can amplify a few reco-level tail counts into a visible unit-area unfolded
tail.

Run from this directory:

```sh
root -b -l -q 'toyUnfoldDebug.cc()'
```

Useful knobs:

```cpp
toyUnfoldDebug(
  2000000, // response events
  1800,    // pseudo-data events
  7.0,     // truth spectrum power-law slope
  0.18,    // fractional pT smearing
  10,      // max Bayes iterations
  12345,   // random seed
  9,       // reco tail bin where extra counts are injected
  2,       // extra tail counts
  true,    // run high/low/poor-stat and shape-mismatch scenarios
  6.4,     // alternate pseudo-data truth slope
  1000     // data toys and MC/response toys for total-metric scan
)
```

## What the macro builds

The macro follows this sequence:

1. Generate a steep power-law truth spectrum over the analysis-like bin edges.
2. Smear each truth entry with a Gaussian fractional `pT` resolution.
3. Fill a RooUnfold response object and the explicit 2D response matrix.
4. Generate an independent low-stat pseudo-data sample at reco level.
5. Optionally inject a small number of extra counts into one high-`pT` reco bin.
6. Unfold the reco pseudo-data with `RooUnfoldBayes` for iterations `1..max_iter`.
7. Save the histograms and diagnostic plots.

The default configuration intentionally uses low pseudo-data statistics and two
extra counts in the last reco bin. In absolute counts the tail remains tiny, but
after unit-area normalization the unfolded high-`pT` tail can grow with
iteration and then saturate. That behavior is the diagnostic being tested.

Outputs:

- `toyUnfoldDebug.root`
- `plots/toy_initial_prior_truth.pdf`
- `plots/toy_smeared_reco.pdf`
- `plots/toy_prior_vs_smeared_reco_unit_area.pdf`
- `plots/toy_response_matrix.pdf`
- `plots/toy_pseudo_data_reco.pdf`
- `plots/toy_nominal_equivalent_iterations_vs_prior_counts.pdf`
- `plots/toy_nominal_equivalent_iterations_vs_prior_unit_area.pdf`
- `plots/toy_unfold_iterations_counts.pdf`
- `plots/toy_unfold_iterations_unit_area.pdf`
- `plots/toy_total_metric.pdf`
- `plots/toy_tail_evolution.pdf`
- `plots/scenario_*/nominal_equivalent_iterations_vs_prior_unit_area.pdf`
- `plots/scenario_*/closure_iterations_vs_data_truth_unit_area.pdf`
- `plots/scenario_*/total_metric.pdf`

## ROOT objects

The output ROOT file contains the intermediate objects needed to check the
chain directly:

- `h_truth_response`: high-stat truth spectrum used to train the response.
- `h_reco_response`: the same response-training events after smearing.
- `h_response_matrix`: reco-vs-truth migration matrix filled during response
  training.
- `h_truth_data_expectation`: truth-level pseudo-data expectation before
  smearing.
- `h_data_reco`: low-stat smeared reco pseudo-data, including any injected tail
  counts.
- `h_unfold_iter1` ... `h_unfold_iterN`: unfolded spectra for each Bayesian
  iteration.

These objects are the ones to draw if you want to inspect the initial prior-like
truth distribution, the smeared version, the response matrix, and the reco
pseudo-data before looking at the iteration overlay.

## Plot interpretation

- `toy_initial_prior_truth.pdf` shows the steep truth spectrum used to train
  the response. This is the toy's initial prior-like distribution.
- `toy_smeared_reco.pdf` shows the same response-training events after
  detector smearing.
- `toy_prior_vs_smeared_reco_unit_area.pdf` overlays those two spectra after
  unit-area normalization and includes a reco/truth ratio panel.
- `toy_response_matrix.pdf` shows the reco-vs-truth migration matrix used by
  `RooUnfoldResponse`.
- `toy_pseudo_data_reco.pdf` shows the independent low-stat reco pseudo-data
  input to the unfolding, including any injected tail counts.
- `toy_nominal_equivalent_iterations_vs_prior_unit_area.pdf` is the toy version
  of the nominal analysis data-iteration overlay: unfolded iterations are drawn
  over all bins and compared to the response truth/prior after unit-area
  normalization.
- `toy_unfold_iterations_counts.pdf` shows the unfolded iteration spectra in
  raw counts with an `Unfold / Truth` ratio panel. This checks whether any
  apparent tail feature is actually large in absolute yield.
- `toy_unfold_iterations_unit_area.pdf` shows the same iterations after
  unit-area normalization, but compared to the toy's generated data truth. This
  is a closure check, not the exact nominal-analysis comparison.
- `toy_total_metric.pdf` is the toy equivalent of
  `plots_unfolding_itertotal_*/c_total_metric_*.pdf`. It scans iteration and
  combines the iteration-to-iteration deviation, pseudo-data toy RMS, and
  MC/response toy RMS across all active bins. The minimum of the total curve is
  the selected best iteration.
- `toy_tail_evolution.pdf` tracks the normalized content of the two highest
  bins as a function of iteration, making the rise-and-saturation behavior easy
  to see.

## Scenario scan

With `run_stat_shape_scan = true`, the macro also writes scenario-specific
directories:

- `scenario_same_shape_highstat`
- `scenario_same_shape_lowstat`
- `scenario_same_shape_poorstat`
- `scenario_different_shape_highstat`
- `scenario_different_shape_lowstat`
- `scenario_different_shape_poorstat`

The scenario statistics are chosen so the high-`pT` reco input is sparse but not
empty:

- high-stat scenarios use at least 200000 pseudo-data events and no tail-count
  floor.
- low-stat scenarios use at least 12000 pseudo-data events and enforce at least
  5 reco counts in bins 6-9.
- poor-stat scenarios use at least 3000 pseudo-data events and enforce at least
  1 reco count in bins 6-9.

The count floor is applied after the truth-to-reco smearing step. It is only
there to keep the high-`pT` reco input inspectable instead of letting the
steep-spectrum toy produce completely empty tail bins by chance.

Each directory contains:

- `reco_pseudo_data.pdf`: the reco input to the unfolding.
- `nominal_equivalent_iterations_vs_prior_unit_area.pdf`: the analysis-like
  all-bin iteration overlay against the response truth/prior.
- `closure_iterations_vs_data_truth_unit_area.pdf`: the same unfolded
  iterations compared to the actual generated toy truth.
- `total_metric.pdf`: the `itertotal`-style best-iteration diagnostic using
  data toys, MC/response toys, and iteration-to-iteration deviation across all
  bins.
- `tail_evolution.pdf`: the high-bin iteration evolution only.

Use the `total_metric.pdf` files when comparing to
`Unfolding/plots_unfolding_itertotal_dijet0_ptrecoweight0`. Use the
`nominal_equivalent_iterations_vs_prior_unit_area.pdf` files when comparing to
the nominal all-bin iteration overlay.

## Cent3 replay

`cent3ReplayToy.cc` is a targeted replay of the real Cent3 mechanism. It uses
the real Cent3 response, purity, efficiency, response uncertainties, and input
binning from:

- `../Unfolding/unfolding_output_dijet0_ptrecoweight0.root`
- `../HistMaker/inputdatarecohist_jet_isMB0_dijet0.root`

Run from this directory:

```sh
root -b -l -q 'cent3ReplayToy.cc(1000,20)'
```

Outputs are written to `plots/cent3_replay/`:

- `reco_input_shape_compare.pdf`
- `smooth_scaled_total_metric.pdf`
- `real_cent3_total_metric.pdf`
- `smooth_real_tail_total_metric.pdf`
- matching `*_iterations_vs_prior_unit_area.pdf` files

`real_cent3_total_metric.pdf` reproduces the real Cent3 total-metric behavior
with the same normalization used by the analysis redraw. The `smooth_real_tail`
case isolates the effect of replacing only the last two reco bins with the real
Cent3 tail.

## Cent3 tail probability

`cent3TailProbability.cc` tests how unusual the Cent3 last-bin reco shape is if
the expected reco shape is the Cent3 MC reco spectrum scaled to the data in bins
1-5.

Run from this directory:

```sh
root -b -l -q 'cent3TailProbability.cc(1000000)'
```

Outputs are written to `plots/cent3_tail_probability/`. The relevant result is
that Cent3 has a low `[43,51]` count and a non-low `[51,60]` count:

- expected `[43,51]` = 60.1, observed = 34.2,
- expected `[51,60]` = 9.37, observed = 12.2,
- expected `[51,60]/[43,51]` = 0.156, observed = 0.357.

In one million Poisson pseudo-experiments from the smooth MC expectation:

- `P([43,51] <= observed && [51,60] >= observed) = 3.4e-05`,
- `P([51,60]/[43,51] >= observed ratio) = 2.5e-03`.
