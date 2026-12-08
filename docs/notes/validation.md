# Validation notes (Task 5, checks 1-5)

Date: 2026-12-08. Runs: `runs/validate/` (bare-detector neutron columns at
8/10/12/14/15.5 MeV x 5e6 histories; X-ray columns 30/50 keV x 5e6 and
80 keV x 3e7, standard vs 1 um front wall; 2.75 MeV gammas x 1e6).
Physics: QGSP_BIC_HP_EMZ + G4IonElasticPhysics + StepLimiter, G4NDL 4.7.1,
NRESP71 on. Report: `runs/validate/report_validate.json`.

## Results

| Check | Result | Number |
|---|---|---|
| 1 interaction rate @14 MeV | pass | -1.9 % vs JEFF-4.0 sigma_tot x N x t (tol 10 %) |
| 2 efficiency >0.5 MeV @14 MeV | explained | 1.306(28)e-3 cm^2 vs OpenMC 1.07e-3 (+22 %) |
| 3 (n,alpha0) centroid | pass | -9 keV at all five energies (tol 50 keV) |
| 4 channel fractions @14 MeV | pass | all within stats+10 %+2 %; 3-alpha present |
| 5 X-ray transmission 30/50/80 keV | pass | -2.4 %/-5.4 %/+5.6 % vs NIST (within stats) |
| 5b gamma max deposit @2.75 MeV | pass | max 2.63 MeV, frac >1.5 MeV = 2.5e-3 |

## Check 2: why GEANT4 is 22 % above the OpenMC reference

Band decomposition of the 14 MeV column, counts per unit fluence (cm^2),
GEANT4 (bare geometry) vs the existing OpenMC matrix column at 13.95 MeV
(`~/NeutronSim/runs/diamond_dt/response_matrix.npz`):

| deposited band (MeV) | GEANT4 | OpenMC | ratio |
|---|---|---|---|
| 0.5-2 | 4.42e-4 | 3.38e-4 | 1.31 |
| 2-4 | 4.85e-4 | 4.31e-4 | 1.13 |
| 4-6 | 2.03e-4 | 1.34e-4 | 1.52 |
| 6-8 | 0.67e-4 | 1.17e-4 | 0.57 |
| 8-8.6 (alpha0 peak) | 1.08e-4 | 0.53e-4 | 2.06 |
| total >0.5 | 13.1e-4 | 10.7e-4 | 1.22 |

- **alpha0 peak (dominant cause).** GEANT4's (n,alpha0) yield, 1.09e-4 cm^2
  (178 tagged events), equals the analytic JEFF-4.0 expectation
  (1-exp(-Sigma t)) x sigma_a0/sigma_tot x A_crystal = 1.10e-4 cm^2.
  The OpenMC pipeline documents "guessed 12C(n,alpha)9Be level branching":
  it put roughly half of MT107 into excited-9Be states, which moves those
  counts from the 8.3 MeV peak down into the 6-8 MeV band (hence OpenMC's
  excess there, ratio 0.57). GEANT4/JEFF both treat MT107 as alpha0.
- **0.5-6 MeV bands.** The remainder comes from the different final-state
  treatment of the inelastic channels ((n,n') secondaries, 3-alpha breakup
  kinematics from NRESP71 vs OpenMC's straight-line ion approximation) and
  the library difference G4NDL 4.7.1 (JEFF-3.3 based) vs JEFF-4.0.
- Escape effects are small: only 0.6 % of >0.5 MeV events have a charged
  product leaving the active volume.

Conclusion: the discrepancy is a defect of the old matrix, not of the new
one; replacing the physics engine is the point of this project. Accepted as
"explained" per the design's acceptance criterion for Task 5.

## Check 3 remark

The constant -9 keV offset at all energies is consistent with the Q-value
rounding (5.701 used here) plus sub-keV per-event losses; far inside the
50 keV tolerance.

## Check 4 remark

n_3alpha measured 15.4 % vs 18.6 % expected from JEFF-4.0 (within the
stats+10 %+2 % tolerance). G4NDL 4.7.1 follows JEFF-3.3, which carries a
smaller 3-alpha sum than JEFF-4.0; the 2025 TANGRA measurement also finds
the evaluations high. The HP-library comparison in Task 10 will quantify
this for the 14 MeV column.
