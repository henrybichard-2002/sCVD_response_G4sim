# Decision log

## Physics list (Task 3)
`G4PhysListFactory` reference list **QGSP_BIC_HP_EMZ** (EMZ = EmStandard
option4), plus `G4IonElasticPhysics` and `G4StepLimiterPhysics` registered on
top. BIC chosen over BERT for the ion cascade (better light-ion final states
at these energies); recorded in every sidecar as
`QGSP_BIC_HP_EMZ+G4IonElasticPhysics+StepLimiter`. Fluorescence, Auger and
PIXE are switched on per macro (`/process/em/fluo` etc.). Production cuts
1 um in `CrystalRegion` via `/run/setCutForRegion`; step limiter 5 um in the
crystal (`config/detector/*.yaml: simulation.step_limit_um`).

## NRESP71 12C breakup (Tasks 3, 5)
`/process/had/particle_hp/use_NRESP71_model true` in every macro. The
`G4ParticleHPManager` is instantiated in `main()` before the macro executes,
otherwise the UI command does not exist yet (it is only registered when the
manager singleton first comes up). Validation check 4 confirms three-alpha
final states are produced (586 tagged 3-alpha events in the 14 MeV column);
no fallback from design section 8 was needed.

## HP library (Tasks 3, 10)
Default: G4NDL 4.7.1 from the conda-forge geant4 package (JEFF-3.3 based).
The planned cross-run with an IAEA-converted ENDF/B-VIII.0 library is
blocked for automation: nds.iaea.org sits behind a Cloudflare browser
challenge (HTTP 403 cf-mitigated: challenge), and the IAEA download-endf
service answers 402. `tools/fetch-hp-library` is ready once the owner
downloads the tarball manually (or the site allows a browser). Library
sensitivity is meanwhile bounded numerically against JEFF-4.0 partials
extracted from the owner's OpenMC data
(`data/nuclear/reference/c12_jeff40_partials.json`): elastic fraction
+1.7 pp, (n,alpha0) equal, 3-alpha -3.2 pp (validation check 4).

## Geometry sources (Task 1)
All housing/carrier/electrode values are placeholders flagged in
`config/detector/b7_placeholder.yaml` and the README, pending the CIVIDEC
B7 datasheet (design section 10). Crystal 4.5 x 4.5 x 0.5 mm from the B7
product description. The geometry hash (FNV-1a 64 over all geometry
parameters, not SHA1 - no external dependency in C++) is in every sidecar
and build-matrix refuses to mix hashes.

## Gain and resolution defaults (Task 9)
From `gain-trend` over 30 measured runs with a fitted 8.3 MeV alpha peak:
gain 106.03 mV/MeV (stored DAQ axis assumes 100); relative resolution
sigma/E = 1.40 % at the peak (one peak constrains one point:
`with_resolution(noise_kev=0, relative=0.0140)` is the default suggestion).
Caveat: the peak energy assumed 8.299 MeV (14.0 MeV neutrons); the actual
D-T mean energy at the detector angle shifts gain by up to ~1 %.

## Two gain states, not a rate slope (Tasks 9-10 revision)
The per-run alpha centroids are bimodal, not a linear trend in rate:
~882 mV in every short run taken after a warm-up (15/18/25 Sep, 123-2253
c/s) and ~820 mV dominating the 02-03 Sep overnight steady acquisition
(18 c/s) - a 7.3 % lower amplitude state. The gain-trend linear fit
(intercept 106.03, slope 2.28e-4 mV/MeV/cps) is a mis-specified model of
this bimodality; the slope is NOT evidence of a rate effect. Both states
coexist in one spectrum: the cumulative 02092026 file shows two resolved
peaks (820/895 mV), and even the clean 15092026 run carries a ~40 % low-side
shoulder at 92.7 % relative amplitude. Consistent with a charge-collection /
polarisation state that settles after warm-up (the 18 Sep runs note "5 min
warmup"). Consequences: use the per-run gain fitted from that run's own
alpha peak (98.2 mV/MeV for the 0209 acquisition, 106.0 for the later
campaigns); the empirical gain-vs-rate hook in the pulse-train model stays
a constant; modelling the second amplitude state (e.g. a two-component
response or a CCE tail) is future work for the owner, flagged in check 8.

## Unfolding the 08 Dec high-power run (new task, 2026-12-08)
`b7response unfold` inverts a measured PicoDAQ h5 spectrum to incident
fluence with MLEM over the absolute matrices. Decisions:
- **Two-state forward model.** The 08 Dec conditioning run reproduces the
  two amplitude states on BOTH channels (a: 90.8/84.7 mV/MeV, b:
  116.8/107.7; separations 6.6/7.7 %), so the forward operator is the
  weighted sum of the matrix mapped at each state's gain and width. The
  states are fitted per channel from the alpha peak inside an inflated
  DAQ-ROI window, bounded to 2-13 % separation and <4.5 % width so the
  three-alpha edge cannot masquerade as a state.
- **Channel b is a second detector** (count ratio 4.3, rate correlation
  0.94); the owner confirmed (08 Dec) both channels are B7 diamonds of
  the same geometry, so one set of matrices serves both.
- Day-to-day processing moved to the standalone **~/DiamondAnalysis**
  repository (package `diamond_analysis`, CLI `ddaq`): it consumes raw
  PicoDAQ h5 plus the matrix npz from this repo and owns the unfolding /
  analysis workflow. This repo stays the GEANT4 response-matrix producer.
- **X-rays are refused**: <=120 keV deposits are below both triggers.
  Neutrons below ~2.3 MeV and gammas below ~0.8 MeV are reported as
  unconstrained (sensitivity < 5 % of max), not as zero flux.
- **Fit window** ends at a 9.2 MeV deposit: the ~0.7 % of counts above it
  are discharge pickup / pile-up (conditioning run), present on both
  channels and not reproducible by any incident spectrum in 1-16 MeV.
- IAEA G4NDL-format ENDF-B-VIII.1 and JEFF-4.0 (from the owner's manual
  download, staged under data/nuclear/ with the auxiliary G4NDL folders
  the IAEA README requires) re-run the full neutron grid for a library
  systematic on the unfolded flux; runs 20261208_neutron_endfb81 and
  _jeff40.

## 2026-12-10: final production matrix set (extended grids, higher stats)

* Grids per owner request (09 Dec): gamma extended to 0.1-10 MeV (25 keV,
  396 cols, 4e6/col) so capture/inelastic lines sit inside the grid;
  X-ray extended to 1-500 keV (1 keV, 499 cols, 4e6/col; 1 keV lower edge
  represents "from 0" - below that nothing reaches the crystal); neutron
  rerun at 8e6/col (4x statistics). All on geometry e95beb410d350316.
* 8e6 neutron matrix consistent with the 2e6 baseline (total-response
  ratio 1.0002, rms 2.4 % = column stats). Baseline kept as
  *_2e6.npz for the library comparisons.
* Re-unfold of the 08 Dec run with the final set: DT band stable; the
  gamma constrained flux rises x2.3-2.5 because two thirds of it sits at
  3-10 MeV, which the old 3 MeV cap could not represent. Earlier gamma
  totals were biased low by construction.
* JEFF-4.0 systematic (10 Dec): DT band -7/-11 % via +13 % 12C
  breakup-continuum response at 14 MeV (alpha peak unchanged). G4NDL-vs-
  JEFF spread (~10 %) quoted as the DT-band library uncertainty.
* Matrices merged into DiamondAnalysis (matrices/ + provenance README).
