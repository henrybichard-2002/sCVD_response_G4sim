import json
from pathlib import Path

import numpy as np
import pytest

from b7response.events import EVENT_DTYPE

REPO = Path(__file__).resolve().parents[1]


def write_column(
    events_dir: Path,
    index: int,
    edep_kev: np.ndarray,
    emin_mev: float,
    emax_mev: float,
    histories: int = 10000,
    beam_area_cm2: float = 2.56,
    geometry_hash: str = "cafebabe00000000",
) -> None:
    """Write a synthetic b7events-v1 column (bin + sidecar)."""
    events_dir.mkdir(parents=True, exist_ok=True)
    rec = np.zeros(len(edep_kev), dtype=EVENT_DTYPE)
    rec["edep_kev"] = edep_kev
    rec["einc_kev"] = 0.5 * (emin_mev + emax_mev) * 1e3
    rec["depth_um"] = 250.0
    rec["channel"] = 1
    prefix = f"col_{index:04d}"
    rec.tofile(events_dir / f"{prefix}.bin")
    sidecar = {
        "format": "b7events-v1",
        "record_bytes": 20,
        "fields": [],
        "mode": "grid",
        "particle": "neutron",
        "emin_mev": emin_mev,
        "emax_mev": emax_mev,
        "histories": histories,
        "n_events": len(edep_kev),
        "beam_area_cm2": beam_area_cm2,
        "geometry_hash": geometry_hash,
        "physics_list": "test",
        "hp_library": "test",
        "seed": 1,
        "version": "0.1.0",
    }
    (events_dir / f"{prefix}.json").write_text(json.dumps(sidecar))


@pytest.fixture
def toy_run(tmp_path: Path) -> Path:
    """A fake 3-column run directory with a grid snapshot and run.json."""
    run_dir = tmp_path / "run"
    for sub in ("config", "events", "matrix", "plots", "report"):
        (run_dir / sub).mkdir(parents=True)
    grid_yaml = """\
name: toy
particle: neutron
incident: {emin_mev: 13.0, emax_mev: 13.3, bin_mev: 0.1, sampling: uniform}
deposited: {emin_mev: 0.0, emax_mev: 16.0, bin_mev: 0.5}
histories_per_column: 10000
direction: [0, 0, 1]
"""
    (run_dir / "config" / "toy.yaml").write_text(grid_yaml)
    (run_dir / "config" / "run.json").write_text(
        json.dumps({"grid": "toy.yaml", "detector": "det.yaml"})
    )
    rng = np.random.default_rng(42)
    for i in range(3):
        emin = 13.0 + 0.1 * i
        write_column(
            run_dir / "events",
            i,
            edep_kev=rng.uniform(100, 9000, size=200 + 50 * i).astype(np.float32),
            emin_mev=emin,
            emax_mev=emin + 0.1,
        )
    return run_dir
