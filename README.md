# B7Response

GEANT4 response matrices and a rate-dependent pulse-train model for the CIVIDEC B7
single-crystal CVD diamond detector in a mixed D-T / D-D neutron, gamma and soft X-ray
field. Design: `docs/superpowers/specs/2026-12-08-b7-response-matrix-design.md`;
plan: `docs/superpowers/plans/2026-12-08-b7-response-implementation-plan.md`.

## Build

```bash
conda env create -f environment.yml      # env "b7-geant4": GEANT4 11.5 (noqt), toolchain, python
conda activate b7-geant4
pip install -e .                         # python package + CLI "b7response"
cmake -S g4 -B g4/build && cmake --build g4/build -j   # GEANT4 app "b7sim"
```

## Run

```bash
b7response run-grid   --grid config/grids/neutron_1-16MeV_25keV.yaml \
                      --detector config/detector/b7_placeholder.yaml  # resumable
b7response build-matrix runs/<run>                                    # -> npz + plots
b7response efficiency  --matrix ... --ph-window 3.75 10 --inc-window 13 15
b7response pulse-train --components config/components/reference_90kV40mA.yaml \
                       --daq config/daq/picodaq_default.yaml
b7response validate    runs/<run>
```

Matrices are written in the npz layout read by the existing `diamond_response`
package (`inc_edges`, `dep_edges`, `matrix` (deposited, incident), `error`,
`histories`, `beam_area_cm2`, `stats`), so its `fold`, `compare` and `unfold`
work unchanged. Normalisation is absolute: `pulses / histories * beam_area_cm2`.

## Placeholders

Values not yet confirmed from the B7 datasheet are flagged `placeholder: true`
in `config/detector/b7_placeholder.yaml` and listed here. They must be replaced
when the datasheet or drawing is supplied; X-ray results are provisional until then.

| Parameter | Placeholder value |
|---|---|
| Electrode metallisation | 100 nm Au over 50 nm Cr, 4.0 x 4.0 mm |
| Dead layers (front/back/lateral) | 0 |
| Carrier | 1.6 mm FR4 |
| Housing front wall | 1.0 mm aluminium |
| Housing side/back walls | 2 mm aluminium |
| Front window | none |

A geometry hash derived from all geometry parameters is written into every
output file; matrices built with different geometry cannot be mixed unnoticed.

## Repository layout

See design section 6.1. In short: `g4/` the GEANT4 application `b7sim`;
`src/b7response/` the Python package; `config/` detector, grids, components,
DAQ and pulse-template YAML; `data/` measured runs, traces, nuclear libraries;
`runs/<YYYYMMDD_HHMM_name>/` one folder per simulation run (config, logs,
events, matrix, plots, report — events/logs/matrix git-ignored); `results/`
curated final matrices and figures. A run is complete only when
`report/summary.json` exists; the driver writes it last.
