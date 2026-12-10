# Unfolded incident spectra (run HighPowerConditioning08122026_10mm)

Produced by `b7response unfold` (MLEM over the absolute response matrices;
see `src/b7response/unfold.py`). Reproduce with:

```
b7response unfold data/measured/HighPowerConditioning08122026_10mm_run.h5 \
  --channel a b \
  --matrix neutron=results/matrices/response_matrix_neutron_neutron_1-16MeV_25keV.npz \
  --matrix gamma=results/matrices/response_matrix_gamma_gamma_0.1-10MeV_25keV.npz
```

The run: 11053 s high-power conditioning, generator power-stepping
20-120 mA / 100-120 kV, actuator at 10 mm ("0 mm is at Pb12mm"), two
active DAQ channels. The channels are **two different detectors** (rate
correlation 0.94, count ratio ~4.3) - owner-confirmed (Dec 2026) to both
be B7 diamonds of the same geometry, so one set of matrices serves both.

## Forward model

* Two amplitude states per channel, fitted from the DT alpha peak
  (the two-state finding of `docs/notes/decisions.md`, reproduced here):
  channel a 90.8 / 84.7 mV/MeV (weights 0.51/0.49), channel b
  116.8 / 107.7 mV/MeV (0.43/0.57). The response is the weighted sum of
  the matrix mapped at each state's gain and within-state resolution.
* Fit window: trigger + 5 mV up to a 9.2 MeV deposit at the high-state
  gain. Counts above the window (~0.7 %, discharge pickup / pile-up at
  these conditioning power levels) are excluded.
* MLEM, 2000 iterations; Poisson-bootstrap errors (30 replicas).
  Headline integrals move by ~1 % (total, DT band) between 300 and 2000
  iterations; the D-D band by ~10 %; the gamma total by ~10 %.

## Headline numbers (time-averaged over the 3.07 h run)

Final matrix set (10 Dec): neutron 8e6 histories/column, gamma grid
extended to 0.1-10 MeV (4e6/col).

| | channel a | channel b |
|---|---|---|
| neutron flux above 2.2 (2.6) MeV | 3.77e5 cm^-2 s^-1 | 9.49e4 cm^-2 s^-1 |
| DT band 13-15.5 MeV | 2.21e5 | 6.14e4 |
| DT line position | 13.9-14.1 MeV | 13.9-14.1 MeV |
| D-D band 2-3 MeV (weak) | 3.4e4 | 9.6e3 |
| gamma flux (constrained range) | 1.51e5 above 0.8 MeV | 3.32e4 above 1.0 MeV |
|   of which 0.8-3 MeV | 5.1e4 | 1.1e4 |
|   of which 3-10 MeV (new grid) | 1.0e5 | 2.2e4 |
| DT flux at peak power step | 3.8e5 | 1.1e5 |
| chi2/ndof of the refit | 14.6 | 16.2 |

Versus the first matrix set (neutron 2e6, gamma capped at 3 MeV): DT band
stable (+1.4 % / +0.2 %), constrained neutron totals -3 %, D-D down ~25 %
(weakly constrained, as flagged). The big mover is gamma: the 0.1-3 MeV
grid forced all gamma counts into <= 3 MeV bins; with the grid extended
to 10 MeV, two thirds of the gamma flux lands at 3-10 MeV (capture /
inelastic lines: H 2.22, 12C 4.44, 16O/16N 6.13, Fe ~7.6 MeV region).
The earlier gamma totals were therefore biased low; use these.

The DT flux vs time (`dt_flux_time.png`) follows every power step:
ROI rate divided by the ROI efficiency for the unfolded DT shape
(1.13e-4 cm^2 for a, 1.11e-4 cm^2 for b; the ROIs sit on the alpha peak).

## What this run cannot constrain

* **X-rays (<= 120 keV)**: deposits stay below both triggers (50 / 75 mV).
  No X-ray spectrum or flux can be derived; the tool refuses the xray
  matrix. A dedicated low-threshold (or current-mode) run is needed.
* **Neutrons below ~2.3 MeV**: carbon recoils fall below the trigger
  (grey band in the plots). The D-D numbers rest on the top sliver of
  the recoil distribution - treat as indicative.
* **Gammas below ~0.8 MeV**: Compton electrons below the trigger.
* chi2/ndof ~15 reflects real model limits at 6M-count statistics:
  the two gain states drift within the run rather than being two fixed
  values, and the sub-percent discharge-pickup contamination.

## Library systematic (ENDF-B-VIII.1, 09 Dec)

Re-unfolding with the neutron matrix produced from the IAEA ENDF-B-VIII.1
G4NDL translation shifts the constrained totals by < 0.3 %, the DT band
by -1.4 % (a) / -1.9 % (b), the weakly-constrained D-D band by 3-8 %,
and the constrained gamma flux by +2.5 % (a) / +0.1 % (b). Matrix-level
total-response ratios sit at 1.006-1.020 across 1-16 MeV with ~4 %
column statistics. Details: results/matrices/library_comparison.json.

## Library systematic (JEFF-4.0, 10 Dec)

JEFF-4.0 is a larger systematic than ENDF-B-VIII.1. Matrix-level
total-response ratios are similar (1.010-1.020), but the response *shape*
at 14 MeV differs: the alpha peak is unchanged (ratio 0.994) while the
12C breakup continuum (3-7.5 MeV deposits) carries +13 % response -
JEFF-4.0's new carbon evaluation. MLEM then needs fewer DT neutrons to
explain the measured continuum: DT band -7.4 % (a) / -10.9 % (b),
constrained totals -3.1 % / -3.8 %, D-D +6 / +12 % (weakly constrained),
gamma +2.8 % / -2.6 %. Treat the G4NDL-vs-JEFF spread (~10 % on DT) as
the honest library uncertainty on the DT band until the 12C evaluations
are reconciled; the committed headline numbers remain G4NDL 4.7.1.
Details: results/matrices/library_comparison.json.
