# lineNoiseRemovalPaper

Code and supporting files for the revised line-noise removal comparison manuscript.

## Contents

### Revised simulation

- `Simulation.m` — simulation comparing narrow- and wide-band notch filtering, CleanLine, spectrum interpolation, BLASST, ZapLine, and ZapLine-plus.
- `ICcoef.mat` — empirical IC scalp-projection coefficients used by the revised simulation. The revised file contains both brain IC projections and three line-noise IC projections for 19, 32, 64, and 128 channels.

The revised simulation uses three nonstationary line-noise sources projected with empirical line-noise IC scalp maps. For ZapLine, the simulation uses `nremove = 3`, matching the revised manuscript.

### Empirical analysis

- `EmpiricalAnalysis.m` — empirical EEG analysis script supplied with the revised analysis.
- `calcPSD.m` — PSD calculation and local PSD-flattening RMSE.
- `calcSpec.m` — spectrogram calculation and time-resolved RMSE.
- `GSN-HydroCel-129.sfp` — channel-location file used by the empirical analysis.

The empirical analysis script contains environment-specific paths from the analysis machine and may require path adaptation before use.

### Supplementary ZapLine decomposition

- `code/p9100_burstCountSimulationDecomposition.m` — reproduces the additional burst-count analysis reported in Supplementary Figs. S7-S9. It:
  - simulates 19-channel data with three line-noise sources and 60-Hz Gaussian-windowed target bursts at N = 1, 4, 16, and 64;
  - applies ZapLine with `nremove = 3`;
  - repeats the analysis with fixed per-burst amplitude and two total-energy-matched controls;
  - reconstructs ZapLine step by step and decomposes the in-burst error into line-residual and target-removal terms;
  - writes the supplementary figures, tables, machine-readable results, and a run summary.

This script follows the project pipeline convention and writes only to `p9100_burstCountSimulationDecomposition/`. It requires a clean checkout of NoiseTools commit `34b694fcccf0c2c13e150fec72068d98262be406` at `code/external/NoiseTools-34b694f/`.

## Software dependencies

The manuscript analyses use MATLAB and functions from EEGLAB and the line-noise-removal implementations evaluated in the paper, including CleanLine, FieldTrip spectrum interpolation, BLASST/PREP, NoiseTools/ZapLine, and ZapLine-plus. Exact toolbox versions or commits should be matched to the analysis environment when reproducing manuscript results.

## Revision note

The GitHub simulation files were updated on 2026-09-25 to match the revised manuscript: the line-noise model now uses three empirical line-noise IC scalp projections, and ZapLine uses three removed components in the simulation. The empirical analysis files supplied with the revision and the supplementary ZapLine decomposition script were added at the same time.

## License

See `LICENSE`.
