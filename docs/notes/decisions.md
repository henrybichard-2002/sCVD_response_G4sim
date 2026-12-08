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
