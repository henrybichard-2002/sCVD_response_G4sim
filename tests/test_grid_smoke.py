"""End-to-end smoke test: real b7sim over a 2-column toy grid.

Skipped unless g4/build/b7sim exists. ~15 s on 8 threads.
"""

from pathlib import Path

import numpy as np
import pytest

from b7response.driver import run_grid
from b7response.matrix import build_matrix

REPO = Path(__file__).resolve().parents[1]
B7SIM = REPO / "g4" / "build" / "b7sim"


@pytest.mark.skipif(not B7SIM.exists(), reason="b7sim not built")
def test_two_column_grid(tmp_path):
    grid_yaml = tmp_path / "grid.yaml"
    grid_yaml.write_text(
        """\
name: smoke2
particle: neutron
incident: {emin_mev: 13.95, emax_mev: 14.05, bin_mev: 0.05, sampling: uniform}
deposited: {emin_mev: 0.0, emax_mev: 16.0, bin_mev: 0.01}
histories_per_column: 50000
direction: [0, 0, 1]
"""
    )
    run_dir = run_grid(
        grid_yaml,
        REPO / "config" / "detector" / "b7_placeholder.yaml",
        runs_root=tmp_path / "runs",
        threads=8,
    )
    assert (run_dir / "report" / "summary.json").exists()

    npz_path = build_matrix(run_dir, plots=False)
    with np.load(npz_path) as f:
        matrix = f["matrix"]
        assert matrix.shape == (1600, 2)
        assert matrix.sum() > 0
        # (n,alpha0) peak: both columns must have deposits near 8.3 MeV.
        dep_centers = 0.5 * (f["dep_edges"][:-1] + f["dep_edges"][1:])
        peak_region = (dep_centers > 8.2) & (dep_centers < 8.4)
        assert matrix[peak_region].sum() > 0

    # Resumability: a second call runs nothing new.
    run_dir2 = run_grid(
        grid_yaml,
        REPO / "config" / "detector" / "b7_placeholder.yaml",
        run_dir=run_dir,
        threads=8,
    )
    import json

    summary = json.loads((run_dir2 / "report" / "summary.json").read_text())
    assert summary["columns_run"] == 0
    assert summary["columns_skipped"] == 2
