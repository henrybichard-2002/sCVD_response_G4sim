# B7 response: implementation plan

Date: 2026-12-08. Design: `docs/superpowers/specs/2026-12-08-b7-response-matrix-design.md`.
One commit per task; a task is done when its acceptance line holds.

## Task 1 — repository skeleton and environment spec
README, `.gitignore` (policy from design 6.1), `environment.yml` (conda env `b7-geant4`:
`geant4=11.5.0` noqt build, cmake, cxx-compiler, make, python 3.12, numpy, scipy, matplotlib,
pyyaml, h5py, pytest), `pyproject.toml` for package `b7response` with CLI `b7response`,
directory tree with `.gitkeep`s, config YAMLs: `config/detector/b7_placeholder.yaml`
(every placeholder flagged), three grid YAMLs, `config/daq/picodaq_default.yaml`,
`config/pulse/template_analytic.yaml`, `config/components/reference_90kV40mA.yaml`.
**Accepted when:** tree matches design 6.1 and every placeholder value carries `placeholder: true`.

## Task 2 — conda environment created and verified
`conda env create -f environment.yml`. Verify: `geant4-config --version` is 11.5.0;
multithreading on (`geant4-config --features` lists `multithreading`); dataset env vars
set on activation (G4NDL present, `G4PARTICLEHPDATA` or G4NDL path resolvable); cmake and
compiler run. Record findings in `docs/notes/environment.md`.
**Accepted when:** all four checks pass and the note is committed.

## Task 3 — b7sim: geometry, physics, grid source, event output
C++ application under `g4/` (CMakeLists, src/, include/, macros/):
- `DetectorConstruction` built from UI commands (`/b7/det/...`) emitted by the Python side
  from the detector YAML: crystal, electrodes, dead layers, carrier, housing, window, world.
  Geometry hash = SHA1 of the sorted parameter string, exposed in the summary.
- `PhysicsList`: EmStandard_option4 (+fluo/Auger/PIXE), HadronElasticPhysicsHP,
  QGSP_BIC_HP hadron inelastic, IonPhysics + IonElasticPhysics, StoppingPhysics;
  1 um cuts in crystal; step limiter (default 5 um) in crystal.
  `/process/had/particle_hp/use_NRESP71_model true` in every macro.
- `PrimaryGenerator` `grid` mode: particle, bin edges (uniform sample) or fixed energy,
  square source plane covering housing + margin, configurable direction; beam area recorded.
- Sensitive detector + `EventAction`: total deposit in active volume, energy-weighted depth,
  escape flag; channel tag from first hadronic interaction's secondaries (TrackingAction).
- Output: per-thread binary files merged at end of run into one per run: packed records
  (float32 edep_kev, float32 einc_kev, float32 depth_um, float32 time_ns, int16 channel,
  int16 flags) + JSON sidecar (histories, beam_area_cm2, geometry_hash, physics, hp_library,
  seed, version). Only events with edep > 0.
- `macros/smoke.mac` for a few-thousand-event run.
**Accepted when:** b7sim builds in the env and the smoke macro produces events with a valid
sidecar; 14 MeV neutrons show elastic + inelastic channels including alphas (NRESP71 on).

## Task 4 — Python package core: run-grid, build-matrix
`src/b7response/`: `config.py` (YAML -> dataclasses, placeholder tracking), `events.py`
(binary reader), `driver.py` (`run-grid`: one macro per column, sequential columns, MT inside
b7sim, resumable by skipping columns whose output+sidecar exist, run folder layout from design
6.1 with config snapshot written first and `report/summary.json` last), `matrix.py`
(`build-matrix`: events -> npz with `inc_edges`, `dep_edges`, `matrix` (dep, inc), `error`,
`histories`, `beam_area_cm2`, `stats`; normalisation pulses/histories*beam_area_cm2;
`with_resolution(noise_kev, relative)`; CSV + line/heatmap plots), `cli.py`.
Unit tests with synthetic event files; smoke test invokes b7sim if built.
**Accepted when:** pytest passes; a 3-column toy neutron grid runs end to end producing an
npz loadable by `numpy.load` with the exact key set above.

## Task 5 — validation part 1 (physics checks 1-5)
`validate.py` implementing design 7 checks 1-5: interaction rate vs sigma*N*t, 14 MeV
efficiency vs OpenMC 1.07e-3 cm^2, (n,alpha0) centroid E_n-5.70 MeV, channel fractions vs
evaluated partials (tables in `data/nuclear/reference/`), X-ray transmission vs XCOM values,
max photon deposit. Writes `report/validate.json` + markdown. Run on dedicated check columns.
**Accepted when:** checks 1, 3, 5 pass; 2 and 4 pass or the discrepancy is explained in
`docs/notes/validation.md` (design section 8 fallbacks applied if 3-alpha absent).

## Task 6 — efficiency tool
`efficiency.py`: window-to-window efficiency with uncertainty (flat or supplied spectrum
weighting), efficiency-vs-threshold curves, `counts-to-fluence`. mV input via gain.
**Accepted when:** unit test reproduces a hand-computed efficiency from a toy matrix, and
the 13-15 MeV / ROI number from the real matrix is produced with uncertainty.

## Task 7 — pulse-train model (approach 1 rate effects)
`pulse.py` (templates: analytic rise/FWHM/tail, measured-trace import), `daqmodel.py`
(PicoDAQ logic: threshold crossing, height, ToT, pile-up flag, merge_ns, capture dead time
+ re-arm), `pulsetrain.py` (Poisson arrivals, window-local synthesis, superposition,
AC baseline from pulse history, gain(rate) hook). Outputs per design 6.3.
**Accepted when:** validation check 6 passes (20 c/s equals single-event spectrum,
pile-up fraction < 1e-3; synthetic-pulse Poisson expectations within statistics).

## Task 8 — field mode and cross-check (approach 2)
`field` source mode in b7sim (components from YAML -> UI commands: spectra tabulated /
Gaussian / lines / Kramers+filter; parallel or isotropic-from-volume; Poisson arrival times
as vertex time; configured live time). `field-compare` builds the composite spectrum through
the same DAQ model and overlays the pulse-train result.
**Accepted when:** validation check 7 passes (agreement within statistics).

## Task 9 — measured data: import, compare, gain-trend
`tools/import-measured-data` (Windows DATA -> `data/measured/<run>/` + `index.csv`),
`compare` (loader conventions from the existing project: mV/MeV rescale, overflow bin),
`gain-trend` (alpha-peak centroid/width vs mean rate -> empirical gain function and
resolution defaults). Fit resolution to the measured 8.3 MeV alpha peak; set
`build-matrix` defaults from it.
**Accepted when:** check 8 report (alpha-peak position, 3.75-10 MeV shape residuals)
is produced for at least one measured run.

## Task 10 — production matrices and curated results
Full grids: neutrons 1-16 MeV / 25 keV (600 columns, 2e6 each; biasing only if needed),
gammas 0.1-3 MeV, X-rays 1-100 keV. Both HP libraries for the 14 MeV column, difference
reported. Curated npz + efficiency tables + figures into `results/`; `validate` report final.
**Accepted when:** all three matrices in `results/` with stats meeting the target, and the
existing `diamond_response` `compare`/`unfold` accepts them unchanged.

## Task 11 — slide deck
10-12 slides per design 6.5, from `results/` figures. Produced last.
**Accepted when:** deck delivered and owner has the link/file.

## Order and parallelism
1 -> 2 -> 3 -> 4 -> 5 -> (6, 7 in either order) -> 8 -> 9 -> 10 -> 11.
Environment creation (Task 2) is slow (GB-scale downloads); start it in the background and
write Task 3/4 code while it runs.
