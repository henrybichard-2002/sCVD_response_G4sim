# Results

Produced 2026-12-08 from the production runs `runs/20261208_{neutron,gamma,xray}_prod`
(GEANT4 11.5.0, QGSP_BIC_HP_EMZ + ion elastic + NRESP71, G4NDL 4.7.1,
geometry hash e95beb410d350316 — placeholder housing, see
`config/detector/b7_placeholder.yaml`).

## matrices/

Absolute single-event response matrices, pulses per unit fluence (cm^2),
deposited 0-16 MeV in 10 keV bins:

| file | particle | incident grid | histories/column |
|---|---|---|---|
| `response_matrix_neutron_neutron_1-16MeV_25keV.npz` | neutron | 1-16 MeV, 25 keV | 2e6 |
| `response_matrix_gamma_gamma_0.1-3MeV_25keV.npz` | gamma | 0.1-3 MeV, 25 keV | 1e6 |
| `response_matrix_gamma_xray_1-100keV_1keV.npz` | photon | 1-100 keV, 1 keV | 1e6 |

Layout is exactly what `diamond_response.response.ResponseMatrix.load` reads
(verified): keys `inc_edges, dep_edges, matrix (dep, inc), error, histories,
beam_area_cm2, stats`; normalisation `pulses / histories * beam_area_cm2`.
The matrices are unsmeared: apply detector resolution with
`b7response.matrix.ResponseMatrix.with_resolution(noise_kev=0, relative=0.0140)`.
X-ray results are provisional until the real housing/electrode stack is known
(design section 8).

## efficiency/

- `summary.json` - headline numbers at gain 106.03 mV/MeV, resolution 1.40 %:
  ROI 375-1000 mV x incident 13-15 MeV (flat) = **4.703e-4 +- 0.007e-4 cm^2**;
  folded with the D-T line (14.1 MeV, sigma 0.05) = 4.923e-4 cm^2.
- `roi_13-15MeV.txt` - the same plus efficiency vs lower threshold (CSV).

## check7/ (field mode vs matrix route)

180 s mixed-field GEANT4 run (`runs/20261208_field_ref180`, reference
scenario) against the pulse-train fed by the matrices: 2978 vs 2948 triggers
(0.4 sigma), spectrum chi2/dof = 1.17. Pass.

## check8/ (vs measured spectra)

- `compare_15092026_ChanAspectrum_1440.png` + `pulse_train_1509.npz` +
  `band_residuals_1509.npz`: primary comparison (single-gain-state run,
  1249 c/s). Alpha-peak centroid +0.74 %; width 1.22 % sim vs 1.60 % meas;
  3.75-10 MeV absolute rate ratio sim/meas = 0.89. Largest residual: the
  measured low-side shoulder of the alpha peak (7.1-8.1 MeV), the second
  amplitude state / incomplete-charge-collection feature not in the model.
- `compare_02092026_Steady90kV40mA_0000.png` + `pulse_train_calibrated.npz`:
  the long steady acquisition, which contains BOTH amplitude states
  (peaks at ~820 and ~895 mV) and cannot be reproduced with one gain.
  See docs/notes/decisions.md "Two gain states".
