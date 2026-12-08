# Environment verification (Task 2)

Date: 2026-12-08. Host: WSL2 Ubuntu, 32 cores, 14 GB RAM.

Created env `b7-geant4` from `environment.yml` (conda 26.7.1, miniconda3).

Checks, all passed:
- `geant4-config --version` -> **11.5.0** (conda-forge build `noqt*`).
- `geant4-config --has-feature multithreading` -> yes.
- `geant4-config --check-datasets` -> all 12 datasets INSTALLED, including
  **G4NDL 4.7.1** at `$CONDA_PREFIX/share/Geant4/data/NDL4.7.1`.
- Activation sets `G4NEUTRONHPDATA` (11.5 still uses this name; the IAEA
  alternative libraries will be pointed to by overriding it, or
  `G4PARTICLEHPDATA`, in the driver's run environment).
- cmake 3.28+, g++ (cxx-compiler), make, Python 3.12.16 all from the env.

Thermal scattering data (G4NDL-TS) not installed and not needed: thermal
scattering is off by design (section 6.2).

No `mamba` binary; plain `conda env create` was fast (libmamba solver).
