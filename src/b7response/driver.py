"""run-grid: drive b7sim over an incident-energy grid, resumably.

Run folder layout (design 6.1): config/ (YAML snapshots, written first),
logs/ (macros + b7sim output, git-ignored), events/ (binary columns,
git-ignored), matrix/, plots/, report/. report/summary.json is written last;
a run is complete only when it exists.
"""

from __future__ import annotations

import datetime as _dt
import json
import shutil
import subprocess
import time
from pathlib import Path

from .config import Grid, beam_half_size_mm, detector_commands, load_yaml

MACRO_TEMPLATE = """\
/control/verbose 0
/run/verbose 0
/process/em/fluo true
/process/em/auger true
/process/em/pixe true
/process/had/particle_hp/use_NRESP71_model true
/run/numberOfThreads {threads}
{det_cmds}
/b7/out/dir {events_dir}
/b7/out/prefix {prefix}
/run/initialize
/run/setCutForRegion CrystalRegion {cut_um} um
/b7/gun/mode grid
/b7/gun/particle {particle}
/b7/gun/eminMeV {emin:.6f}
/b7/gun/emaxMeV {emax:.6f}
/b7/gun/halfSizeMm {half_size:.3f}
/b7/gun/z0Mm -50.0
/b7/gun/direction {dx} {dy} {dz}
/random/setSeeds {seed} 1
/run/beamOn {histories}
"""


def _git_commit(repo: Path) -> str:
    try:
        return subprocess.run(
            ["git", "-C", str(repo), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except Exception:
        return "unknown"


def default_b7sim(repo_root: Path) -> Path:
    return repo_root / "g4" / "build" / "b7sim"


def create_run_dir(runs_root: Path, name: str) -> Path:
    stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M")
    run_dir = runs_root / f"{stamp}_{name}"
    for sub in ("config", "logs", "events", "matrix", "plots", "report"):
        (run_dir / sub).mkdir(parents=True, exist_ok=True)
    return run_dir


def run_grid(
    grid_yaml: str | Path,
    detector_yaml: str | Path,
    run_dir: str | Path | None = None,
    runs_root: str | Path = "runs",
    b7sim: str | Path | None = None,
    threads: int = 0,
    histories: int | None = None,
    max_columns: int | None = None,
    base_seed: int = 20261208,
    hp_library: str | Path | None = None,
) -> Path:
    """Run every column of the grid; skip columns whose sidecar already exists.

    Returns the run directory. Pass run_dir to resume an existing run.
    """
    grid = Grid.from_yaml(grid_yaml)
    det = load_yaml(detector_yaml)
    repo_root = Path(__file__).resolve().parents[2]
    b7sim = Path(b7sim) if b7sim else default_b7sim(repo_root)
    if not b7sim.exists():
        raise FileNotFoundError(f"b7sim not found at {b7sim}; build g4/ first")
    if threads <= 0:
        import os

        threads = os.cpu_count() or 1
    n_hist = histories or grid.histories_per_column

    if run_dir is None:
        run_dir = create_run_dir(Path(runs_root), grid.name)
    run_dir = Path(run_dir)
    for sub in ("config", "logs", "events", "matrix", "plots", "report"):
        (run_dir / sub).mkdir(parents=True, exist_ok=True)

    # Config snapshot first (design: snapshot before anything runs).
    shutil.copy(grid_yaml, run_dir / "config" / Path(grid_yaml).name)
    shutil.copy(detector_yaml, run_dir / "config" / Path(detector_yaml).name)
    (run_dir / "config" / "run.json").write_text(
        json.dumps(
            {
                "grid": str(grid_yaml),
                "detector": str(detector_yaml),
                "histories_per_column": n_hist,
                "threads": threads,
                "base_seed": base_seed,
                "git_commit": _git_commit(repo_root),
                "b7sim": str(b7sim),
                "started": _dt.datetime.now().isoformat(timespec="seconds"),
            },
            indent=2,
        )
    )

    det_cmds = "\n".join(detector_commands(det))
    half_size = beam_half_size_mm(det)
    dx, dy, dz = grid.direction
    events_dir = run_dir / "events"
    n_cols = grid.n_columns if max_columns is None else min(max_columns, grid.n_columns)

    t0 = time.time()
    n_run = n_skipped = 0
    for i in range(n_cols):
        prefix = f"col_{i:04d}"
        if (events_dir / f"{prefix}.json").exists():
            n_skipped += 1
            continue
        elo, ehi = grid.columns[i]
        if grid.sampling == "centre":
            elo = ehi = 0.5 * (elo + ehi)
        macro = MACRO_TEMPLATE.format(
            threads=threads,
            det_cmds=det_cmds,
            events_dir=events_dir,
            prefix=prefix,
            cut_um=det["simulation"]["cut_um"],
            particle=grid.particle,
            emin=elo,
            emax=ehi,
            half_size=half_size,
            dx=dx,
            dy=dy,
            dz=dz,
            seed=base_seed + i,
            histories=n_hist,
        )
        macro_path = run_dir / "logs" / f"{prefix}.mac"
        macro_path.write_text(macro)
        log_path = run_dir / "logs" / f"{prefix}.log"
        env = None
        if hp_library:
            import os

            env = dict(os.environ)
            # neutron ParticleHP reads G4NEUTRONHPDATA; G4PARTICLEHPDATA
            # only covers charged-particle HP. Set both so the override
            # actually switches the neutron library.
            env["G4NEUTRONHPDATA"] = str(Path(hp_library).resolve())
            env["G4PARTICLEHPDATA"] = str(Path(hp_library).resolve())
        with open(log_path, "w") as log:
            result = subprocess.run(
                [str(b7sim), str(macro_path)], stdout=log,
                stderr=subprocess.STDOUT, env=env,
            )
        if result.returncode != 0:
            raise RuntimeError(f"b7sim failed for {prefix}; see {log_path}")
        n_run += 1
        print(f"  {prefix}: [{elo:.4f}, {ehi:.4f}] MeV done "
              f"({n_run + n_skipped}/{n_cols})", flush=True)

    summary = {
        "grid": grid.name,
        "particle": grid.particle,
        "n_columns": n_cols,
        "histories_per_column": n_hist,
        "columns_run": n_run,
        "columns_skipped": n_skipped,
        "wall_s": round(time.time() - t0, 1),
        "finished": _dt.datetime.now().isoformat(timespec="seconds"),
    }
    first_sidecar = events_dir / "col_0000.json"
    if first_sidecar.exists():
        side = json.loads(first_sidecar.read_text())
        summary["geometry_hash"] = side.get("geometry_hash")
        summary["physics_list"] = side.get("physics_list")
        summary["hp_library"] = side.get("hp_library")
        summary["beam_area_cm2"] = side.get("beam_area_cm2")
    (run_dir / "report" / "summary.json").write_text(json.dumps(summary, indent=2))
    return run_dir
