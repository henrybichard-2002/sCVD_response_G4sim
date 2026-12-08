# B7 diamond detector response: GEANT4 response matrices and a pulse-train model

Date: 2026-12-08. Status: draft for approval.

## 1. Intent

Build a new, standalone project that models the CIVIDEC B7 single-crystal CVD diamond detector in GEANT4 and
produces **absolute response matrices** (pulses per unit fluence, per incident energy bin) for neutrons, gamma rays
and soft X-rays, plus a **rate-dependent pulse-train model** that turns those single-event responses into the
pulse-height spectrum the PicoDAQ actually records, including pile-up, AC baseline shift and an empirical gain drop.

The detector sits in a mixed field from an IEC D-T / D-D neutron source run at roughly 90 kV and 40 mA:
D-D neutrons at 2.45 MeV, D-T neutrons at 14.1 MeV, bremsstrahlung X-rays with an endpoint at the anode voltage,
and gamma rays from aluminium activation (27Mg 0.844 and 1.014 MeV, 28Al 1.779 MeV, 24Na 1.369 and 2.754 MeV).

Why: the owner needs (a) the efficiency of the detector between two pulse-height thresholds for a chosen incident
window (13 to 15 MeV first, any window in general) so that ROI counts become fluence; (b) a matrix accurate enough to
unfold measured pulse-height spectra; (c) a quantitative picture of what the X-ray and gamma background does to the
spectrum, as a pedestal, as pile-up, and as gain drop.

## 2. Context: what already exists and how this project relates to it

- `~/NeutronSim` (WSL Ubuntu) holds `diamond_response`, an OpenMC + Python response-matrix pipeline for the same
  diamond, with MLEM unfolding (`unfold.py`, `mlem.py`), a reactor-field fold, and `compare` against measured spectra.
  Its documented gaps: no gammas or X-rays, guessed 12C(n,alpha)9Be level branching, straight-line ion tracks,
  placeholder resolution, no rate effects. **This project replaces the physics engine, not the unfolding.** Its matrices
  are written in exactly the npz layout `diamond_response.ResponseMatrix.load` reads, so `fold`, `compare` and `unfold`
  there work unchanged with the new matrices.
- `C:\Users\Romul\Analysis\NspectrumUnfolding` holds an older analytic matrix and an unfolding script that rescales the
  matrix to a hard-coded efficiency because the analytic matrix is not absolute. The new absolute matrices make that
  rescaling unnecessary.
- Measured data: `C:\Users\Romul\Analysis\DATA\<run>\all_datasets.npz` + `metadata.json`. Keys used:
  `channel a_spectrum_energy [MeV]`, `channel a_spectrum_amplitude [mV]`, `channel a_spectrum_counts`, the per-second
  rate arrays, `duration [s]`, `channel a_trigger [mV]` (50 mV), `channel a_roi [mV]` (about 375 to 1000 mV),
  `channel a_pulse window [ns]` (2048). The stored energy axis assumes 100 mV/MeV. Total rates in these runs are of
  order 20 counts/s, so pile-up in the existing data should be negligible; the pulse-train model matters for higher
  yields, for the sub-threshold X-ray stream (baseline shift), and for understanding gain drop.
- DAQ: `C:\Users\Romul\DAQ\Pico\picodaq_v2.4` (owner's own Picoscope DAQ). Pulse analysis in `core/analysis.hpp`:
  trigger at a threshold; height = magnitude of the extreme sample after the first crossing; ToT between the first and
  second crossing; area = trapezoid above threshold; `pileup` = another crossing after the first pulse or the window
  already above threshold at its start; `merge_ns` joins quick re-crossings; the scope is dead for the capture window
  (pre + post) plus re-arm. Pre/post window and sample interval are configurable. The pulse-train model reproduces this logic.
- Machine: Windows 11 host; WSL2 Ubuntu 26.04 with conda (miniforge3), 32 cores, 14 GB RAM, ~850 GB free; Docker Desktop
  present. No GEANT4 anywhere yet, no prior GEANT4 code.

## 3. Goals, non-goals, anti-goals

Goals
1. Absolute single-event response matrices for the B7: neutrons (default 1 to 16 MeV in 0.025 MeV bins, matching the
   existing field grid), gamma rays (0.1 to 3.0 MeV) and X-rays (1 to 100 keV), all on a common deposited-energy grid
   (0 to 16 MeV, 10 keV bins), in the existing npz layout, with statistical uncertainties.
2. An efficiency tool: for a pulse-height window and an incident-energy window, counts per unit fluence (cm^2), with
   uncertainty, plus efficiency-versus-threshold curves and a counts-to-fluence helper.
3. A pulse-train model that takes component rates and produces the recorded spectrum through a model of the Cx-L pulse
   and the PicoDAQ pulse analysis: pile-up, dead time, AC-coupling baseline shift, empirical gain drop.
4. Approach 2 as a cross-check: a `field` source mode in the same GEANT4 application that samples the whole mixed field
   with arrival times, so the composite spectrum can be built from true per-event deposits and compared with the
   matrix-based pulse-train result.
5. Validation against physics expectations and against the measured spectra in `Analysis\DATA`.
6. A top-level slide deck explaining the process, produced when everything else is complete.

Non-goals
- Re-implementing unfolding. The existing MLEM in `diamond_response` is used through the shared npz format. A thin
  wrapper may call it when that package is importable.
- Simulating the IEC reactor or the neutron/X-ray/gamma fields themselves (OpenMC covers the neutron field already).
  This project takes fluence rates and spectra as inputs.
- A waveform-accurate electronics model. The pulse shape is a template with a few parameters, fitted to a measured trace.
- Predicting diamond polarisation or amplifier saturation from first principles. These enter as an empirical gain
  function fitted to data.

Anti-goals (failure even if it runs)
- A matrix that is not absolute, or whose normalisation depends on a beam area that is not recorded.
- Matrices that cannot be dropped into the existing `compare`/`unfold` tools.
- A geometry whose dimensions are silently assumed. Every placeholder must be marked as such in the config and README.
- A pile-up model that cannot be checked against the DAQ's own pile-up flags and dead-time counters.

## 4. Constraints

- GEANT4 runs on Linux (WSL Ubuntu), from conda-forge (`geant4` 11.5.0, `noqt` build, with the G4NDL 4.7.1 data packages and HDF5), in a new conda environment. Builds live on the
  Linux filesystem for speed. The repository is `~/B7Response` in WSL, reachable from Windows via `\\wsl$\Ubuntu`.
- 14 GB RAM in WSL: run with the particle-HP data loaded once (shared between threads); keep per-event output small.
- The neutron incident grid must be able to equal the existing field grid (1 to 16 MeV, 0.025 MeV) for `compare`.
- Only events with non-zero energy deposit are stored; roughly one neutron in two hundred interacts.
- Python 3.12, numpy, scipy, matplotlib, PyYAML, h5py, pytest. No ROOT dependency.

## 5. Approaches considered

1. **Response matrices plus a Python pulse-train model (chosen).** GEANT4 computes single-event deposits per particle
   type and incident energy; everything rate-dependent happens in Python and reruns in seconds. Trade-off: the pile-up
   model is a template-based approximation of the electronics, but it can be checked against Picoscope traces and the
   DAQ's pile-up flags.
2. **End-to-end GEANT4 run of the mixed field (built as well, as a cross-check).** Sample all components with
   timestamps inside GEANT4. Closest to one experiment, but every change of rate or field costs a full run, and it does
   not by itself yield reusable matrices. Here it is implemented as a second source mode of the same application and
   used to verify approach 1, not as the primary tool.
3. **Python-only GEANT4 through geant4_pybind (rejected).** No C++ build step, but per-step Python callbacks are slow
   and multithreading is awkward; with hundreds of millions of histories per matrix this is impractical.

The owner picked approach 1 and asked for approach 2 to be carried out in parallel.

## 6. Design

### 6.1 Repository layout: one repository holds everything

Everything belonging to the project lives under `~/B7Response` in WSL (reachable from Windows as
`\\wsl$\Ubuntu\home\Romulus1\B7Response`): code, configuration, documents, copies of the measured data used,
every run with its logs and outputs, and the curated results. Git tracks what is small and reproducible; bulky raw
files stay in the tree but are git-ignored and are re-creatable from the tracked config.

```
~/B7Response/
  README.md                      build, run, placeholders, layout of a run folder
  environment.yml                conda env "b7-geant4": geant4 11.5 (noqt), cmake, compilers, python deps
  pyproject.toml                 python package b7response, CLI entry point
  .gitignore                     see policy below
  docs/
    superpowers/specs/           design documents (this file)
    superpowers/plans/           implementation plans
    notes/                       decision log: physics list, HP library, NRESP model, geometry sources
    slides/                      slide-deck source and exported figures (end of project)
  g4/                            GEANT4 application b7sim: CMakeLists.txt, src/, include/, macros/; build/ ignored
  src/b7response/                python package
  config/
    detector/                    b7_placeholder.yaml (every placeholder flagged), later b7_datasheet.yaml
    grids/                       neutron_1-16MeV_25keV.yaml, gamma_0.1-3MeV_25keV.yaml, xray_1-100keV_1keV.yaml
    components/                  reference_90kV40mA.yaml: component spectra and rates for the pulse-train model
    daq/                         picodaq_default.yaml: threshold, pre/post window, sample interval, merge, re-arm
    pulse/                       template_analytic.yaml, later template_measured.yaml
  data/
    measured/<run>/              copies of Analysis\DATA runs used here (all_datasets.npz + metadata.json, ~1 MB each)
    measured/index.csv           one row per run: name, start, duration, trigger, ROI, mean rate, notes
    traces/                      Picoscope single-pulse traces for the template
    nuclear/                     IAEA HP libraries (ignored, fetched by a tool), cross-section tables for validation
    detector/                    datasheet / drawings when supplied
  runs/<YYYYMMDD_HHMM_name>/     one folder per simulation run
    config/                      snapshot of every YAML used, geometry hash, git commit, physics list, HP library
    logs/                        b7sim stdout/stderr per column, driver log, timing
    events/                      per-column binary event files (ignored)
    matrix/                      response_matrix_<particle>.npz + CSV (ignored; curated copy goes to results/)
    plots/                       figures (tracked)
    report/                      summary.json, validate report, efficiency tables (tracked)
  results/                       curated final matrices, efficiency tables and figures referenced by the slides (tracked)
  tests/                         pytest; smoke test runs b7sim for a few thousand events
  tools/                         import-measured-data, fetch-hp-library, one-off scripts
```

Git-ignore policy: `g4/build/`, `runs/*/events/`, `runs/*/logs/`, `runs/*/matrix/`, `data/nuclear/*/`, `*.pdaq`,
`__pycache__`. Tracked: everything else, including `runs/*/config`, `runs/*/plots`, `runs/*/report`, `data/measured`
and `results`. A run is complete only when its `report/summary.json` exists; the driver writes it last. The CLI
command `import-data` copies measured runs from `C:\Users\Romul\Analysis\DATA` into `data/measured` and rebuilds
`index.csv`, so comparisons never read from outside the repository.

Git from the start; commits per task.

### 6.2 GEANT4 application `b7sim`

**Geometry (all parameters set from UI commands generated from `config/detector.yaml`).**
- Crystal: sCVD diamond 4.5 x 4.5 x 0.5 mm, density 3.515 g/cm^3, natural carbon (98.9 % 12C, 1.1 % 13C).
- Electrodes: 4.0 x 4.0 mm metallisation on both faces, default 100 nm Au over 50 nm Cr (placeholder).
- Active volume: the crystal under the electrodes, minus optional front/back/lateral dead layers (default 0).
- Carrier: 1.6 mm FR4 (or alumina, selectable) behind the crystal (placeholder).
- Housing: aluminium box around the carrier with a front wall of configurable thickness (default 1.0 mm, placeholder),
  side and back walls (default 2 mm, placeholder), air inside. An optional thin front window material/thickness.
- World: air (or vacuum, selectable).
All placeholder values are flagged `placeholder: true` in the YAML and listed in the README, to be replaced from the
B7 datasheet or drawing when the owner supplies it. A geometry hash is written into every output so matrices built
with different geometry cannot be mixed unnoticed.

**Physics list.** Modular: `G4EmStandardPhysics_option4` with fluorescence, Auger and PIXE enabled (soft X-rays);
`G4HadronElasticPhysicsHP`; `G4HadronPhysicsQGSP_BIC_HP` (or `FTFP_BERT_HP`; builder's call, record it);
`G4IonPhysics` + `G4IonElasticPhysics`; `G4StoppingPhysics`; thermal scattering off. Production cuts of 1 um in the
crystal; a step limiter in the crystal (default 5 um) so ion energy deposition and escape are resolved. The
particle-HP library is configurable through `G4PARTICLEHPDATA` (older releases used `G4NEUTRONHPDATA`): default is the
G4NDL 4.7.1 shipped with the conda package, with a `tools/fetch-hp-library` script for the IAEA-converted ENDF/B-VIII.0
or JEFF-3.3 libraries (https://nds.iaea.org/geant4, unpacked into `data/nuclear/`, with the auxiliary G4NDL folders
copied in as the IAEA instructions require). Which library is used is recorded in the output.

**12C breakup.** GEANT4 contains a multistep model for 12C(n,n')3alpha and the (n,alpha) channels imported from the PTB
code NRESP7.1, inside the particle-HP inelastic final states. It is off by default and is switched on with
`/process/had/particle_hp/use_NRESP71_model true` in every macro; forum reports of the three-alpha channel being
absent correspond to this flag being off. Validation check 4 confirms the alphas appear.

**Source modes.**
- `grid` (approach 1): one particle type; incident energy sampled uniformly within one bin (or at its centre);
  parallel beam at a configurable incidence angle (default normal); uniform over a square that covers the housing
  footprint plus a margin, so scattering from the housing into the crystal is included. The beam area is recorded; the
  matrix normalisation is `pulses / histories * beam_area_cm2`.
- `field` (approach 2): several components, each with a particle type, an energy spectrum and a rate. Spectra:
  tabulated (CSV or the existing `reactor_field.npz` neutron spectrum), Gaussian, discrete lines with intensities, or
  Kramers bremsstrahlung with an endpoint voltage filtered by a configurable material thickness. Geometry of emission:
  parallel beam (default), or isotropic from inside a named volume (for gammas from the activated housing itself).
  Component choice per event is proportional to rate; arrival times are a Poisson process at the total rate, written as
  the primary vertex time; the run simulates a configured live time in seconds.

**Per-event output.** Only events with energy deposited in the active volume. Fields: run/column id, particle,
incident energy (keV), total deposited energy in the active volume (keV), energy-weighted mean depth (um), channel tag,
event time (ns, field mode), escape flag (a charged product left the active volume). Format: binary float32/int32
records with a JSON header, one file per column (grid) or per run (field), merged over threads. A run summary JSON
holds histories, beam area, geometry hash, physics list and HP library.

**Channel tag.** From the secondaries of the first hadronic interaction of the primary in the crystal:
elastic (12C or 13C recoil), (n,alpha0) (alpha + 9Be ground state), (n,alpha)9Be* (alpha + n + 2 alpha), (n,n')3alpha,
(n,p), (n,d), 13C channels, other hadronic, photon-induced electron, none. Used for validation and decomposed plots.

**Running.** Multithreaded (default: all cores). A Python driver writes one macro per column and runs columns in
sequence, skipping columns whose output exists (resumable), like the existing project. Target statistics per column are
set as histories per column (default 2e6 for neutrons, 1e6 for photons) with an optional target relative error on the
counts above 0.5 MeV. An optional cross-section biasing switch for neutron inelastic interactions in the crystal is left
to the builder if run time proves too long.

### 6.3 Python package `b7response`

CLI commands:
- `run-grid`: drive `b7sim` over a grid from YAML; resumable.
- `build-matrix`: per-event files to `ResponseMatrix` npz (`inc_edges`, `dep_edges`, `matrix` shaped (deposited,
  incident), `error`, `histories`, `beam_area_cm2`, `stats`), one file per particle type, plus CSV and plots (response
  lines for chosen energies, heatmap). `with_resolution(noise_kev, relative)` applies the same Gaussian kernel as the
  existing project. Default resolution parameters are fitted to the measured 8.3 MeV alpha peak width.
- `efficiency`: for a pulse-height window (MeV, or mV with a mV/MeV gain) and an incident window, counts per unit
  fluence with uncertainty, assuming a flat spectrum within the window or a supplied spectral shape; efficiency versus
  lower threshold curves; `counts-to-fluence` given a measured ROI rate and live time.
- `pulse-train`: inputs are a component list (name; sampler = matrix column(s) folded with a spectrum, or a field-mode
  event file; rate in Hz), DAQ settings (threshold mV, pre/post window ns, sample interval ns, merge_ns, re-arm time),
  a pulse template (measured trace, or analytic: rise time, FWHM, tail), gain mV/MeV, electronic noise sigma, an
  AC-coupling time constant for baseline shift (off until a value is known), and an optional gain function of rate.
  Algorithm: Poisson arrival times for a configured duration; amplitude = deposit x gain x gain function; pulses are
  synthesised only in windows around threshold crossings (not as one continuous waveform), neighbours within the
  window are superposed; the baseline at each window is the AC-coupled response to the preceding pulse history; the
  PicoDAQ analysis is reproduced (crossing, height, ToT, pile-up flag, dead time). Outputs: pulse list (time, height,
  ToT, pile-up flag), spectra for all / clean / pile-up-flagged pulses, the single-event spectrum for comparison,
  and a table of alpha-peak centroid, ROI counts and pile-up fraction versus rate.
- `field-compare`: build the composite spectrum from a field-mode run with its true event times, pass it through the same
  DAQ model, and compare with the `pulse-train` result for the same components and rates.
- `compare`: overlay a measured spectrum from a `DATA` folder (same loader conventions as the existing project,
  including the mV/MeV rescale and the overflow bin) with a simulated composite spectrum.
- `gain-trend`: fit the alpha-peak centroid and width in each measured run and plot them against the run's mean rate,
  giving the empirical gain function and resolution.
- `validate`: runs the checks in section 7 and writes a report.

### 6.4 Data flow

```
detector.yaml, grids.yaml ─► run-grid ─► b7sim (grid) ─► per-column events ─► build-matrix ─► R_n, R_gamma, R_x (npz)
                                                                                      │
                             components.yaml, daq.yaml ──────────────────────────────┼─► pulse-train ─► recorded spectrum
                                                                                      ├─► efficiency  ─► cm^2 per ROI
                                                                                      └─► existing diamond-response unfold/compare
components.yaml ─► b7sim (field) ─► timed events ─► field-compare ─► cross-check of pulse-train
DATA/<run> ─► compare, gain-trend
```

### 6.5 Slide deck

A top-level deck (about 10 to 12 slides) for technical colleagues who were not involved in the simulation: why a
response matrix, the detector and its geometry, the GEANT4 model and physics choices, how the matrix is built and
normalised, efficiency between thresholds, the pulse-train model and what the background does, validation against
data, results and limitations. Produced at the end, as a slide artifact unless the owner asks for a file format.

## 7. Validation and acceptance

1. Interaction count per 14 MeV neutron matches sigma_total x N x thickness x area to within 10 %.
2. Counts above 0.5 MeV deposited at 14 MeV agree with the OpenMC-derived 1.07e-3 cm^2 within 15 %; differences are
   explained (ion transport, branching).
3. (n,alpha0) peak centroid at E_n minus 5.70 MeV within 50 keV before smearing, for several E_n.
4. Channel fractions from the tag agree with the evaluated partial cross sections within statistics plus 10 %. In
   particular the 12C(n,n')3alpha channel produces three alphas; if the HP model de-excites 12C* by gamma emission
   instead, this is reported as a failure and section 8 applies.
5. X-ray transmission through the housing front at 30, 50 and 80 keV agrees with NIST XCOM within 5 %; no single photon
   below 3 MeV deposits more than about 1.5 MeV.
6. Pulse-train model: at 20 counts/s the spectrum equals the single-event spectrum and the pile-up fraction is below
   1e-3; at high rates the pile-up fraction and dead-time fraction follow the analytic Poisson expectations within
   statistics (unit test with a synthetic exponential pulse).
7. Approach 2 and approach 1 composite spectra agree within statistics for the same components and rates.
8. Against the measured spectra: the alpha-peak position and the shape between 3.75 and 10 MeV are compared and the
   residuals reported; a quantitative agreement target is not set because the housing geometry is still a placeholder.

## 8. Risks and mitigations

- **12C* breakup in particle-HP.** With the NRESP7.1 model off, GEANT4 does not produce 3 alphas for 12C(n,n')3alpha.
  The model is switched on (section 6.2) and the channel tag exposes any remaining problem immediately. Fallback, in
  order: try the alternative HP library; try the FTFP_BERT_HP list; as a last resort route 12C* above 7.27 MeV through
  Fermi break-up in a custom final-state hook. The chosen remedy is recorded in `docs/notes`.
- **HP library choice** changes the 12C partial cross sections. Both G4NDL and an ENDF/B-VIII.0-based library are run
  for the 14 MeV column and the difference is reported.
- **Run time.** Estimate: 600 neutron columns x 2e6 histories at tens of thousands of histories per second per thread
  on 32 threads is of order an hour. If much slower, enable the biasing option.
- **conda-forge GEANT4 build options** (multithreading, datasets). The environment task verifies both before anything else.
- **Memory.** HP data is shared; per-event output is small; 14 GB is enough. Monitor on the first full run.
- **Placeholder geometry.** The soft X-ray response depends almost entirely on the front wall. Results for X-rays are
  labelled provisional until the datasheet values are in.

## 9. What is left to the builder

- Exact GEANT4 classes for the physics list (BIC vs BERT), step-limiter value, production cuts, biasing details.
- Binary record layout and merge strategy for per-thread outputs.
- The analytic pulse template defaults and how a measured trace is turned into a template.
- Plot styling (follow the existing project's conventions: serif font, major/minor grids, log insets where useful).
- Test layout and the smoke-test event count.

## 10. Inputs still needed from the owner (not blocking; placeholders meanwhile)

- CIVIDEC B7 datasheet or housing drawing: front wall material and thickness, window, electrode metallisation.
- One saved Picoscope trace of a clean single pulse (for the template), and the DAQ pre/post window and sample interval
  used in the measurements.
- Component rates to use as the reference scenario for the pulse-train model (neutron fluence rate at the detector,
  X-ray and gamma rates), or agreement that the first scenario is derived from the measured count rates.
