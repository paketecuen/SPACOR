# Public Campaigns

The public campaign layer is designed to regenerate synthetic evidence without
shipping measurement data.

## Quick Campaigns

```matlab
startup_spacor
spacor.campaigns.run_singlephase_quick()
spacor.campaigns.run_threewire_quick()
```

Quick campaigns verify the nominal behavior of the single-phase and three-wire
identification APIs on deterministic synthetic waveforms.

## Measurement-Degradation Campaigns

```matlab
startup_spacor
spacor.campaigns.run_singlephase_degradation()
spacor.campaigns.run_threewire_degradation()
```

The degradation campaigns perturb synthetic terminal waveforms with controlled
measurement effects such as noise, quantization, gain/offset errors, window
length variation, and filtering/delay effects where implemented by the runtime.

## Campaigns of the Three-Phase Paper

The baseline, stress, and degradation campaigns behind the tables and figures
of the three-phase manuscript are in
`matlab/legacy/runtime/three_wire_validation/`, and the additional tests of
its revision are in `scripts/paper1/`.
[PAPER1_REPRODUCTION.md](PAPER1_REPRODUCTION.md) maps each result to its
script and describes the residual and acceptance columns of the summaries.

## Output Files

Campaigns write regenerated outputs under `results/`, typically including:

```text
summary.csv
parameters.csv
stability.csv
information.csv
method_ranking.csv
candidates.csv
report.mat
figures/
```

These outputs are reproducible artifacts and are not tracked by Git.

## Private Measurements

Private laboratory or field measurements are intentionally absent from this
release.  Future public data packages should be added as explicit, documented
datasets with consent, provenance, and separate checksums.
