"""YAML configuration loading and translation to b7sim UI commands."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml


def load_yaml(path: str | Path) -> dict:
    with open(path) as f:
        return yaml.safe_load(f)


@dataclass
class Grid:
    name: str
    particle: str
    columns: list[tuple[float, float]]  # (elo, ehi) MeV per column
    inc_edges: np.ndarray | None  # MeV, len = n_columns + 1; None if the
    # columns are non-contiguous (validation grids) - no matrix then
    dep_edges: np.ndarray  # MeV
    sampling: str  # uniform | centre
    histories_per_column: int
    direction: tuple[float, float, float]

    @classmethod
    def from_yaml(cls, path: str | Path) -> "Grid":
        cfg = load_yaml(path)
        inc = cfg["incident"]
        dep = cfg["deposited"]
        n_dep = int(round((dep["emax_mev"] - dep["emin_mev"]) / dep["bin_mev"]))
        if "columns_mev" in inc:
            columns = [(float(lo), float(hi)) for lo, hi in inc["columns_mev"]]
            inc_edges = None
        else:
            n_inc = int(round((inc["emax_mev"] - inc["emin_mev"]) / inc["bin_mev"]))
            inc_edges = np.linspace(inc["emin_mev"], inc["emax_mev"], n_inc + 1)
            columns = list(zip(inc_edges[:-1], inc_edges[1:]))
        return cls(
            name=cfg["name"],
            particle=cfg["particle"],
            columns=columns,
            inc_edges=inc_edges,
            dep_edges=np.linspace(dep["emin_mev"], dep["emax_mev"], n_dep + 1),
            sampling=inc.get("sampling", "uniform"),
            histories_per_column=int(cfg["histories_per_column"]),
            direction=tuple(cfg.get("direction", [0, 0, 1])),
        )

    @property
    def n_columns(self) -> int:
        return len(self.columns)


def detector_commands(det: dict) -> list[str]:
    """Translate a detector YAML dict into /b7/det/ UI commands."""
    layers = {l["material"]: l["thickness_nm"] for l in det["electrodes"]["layers"]}
    window = det.get("window", {})
    window_thick = window.get("thickness_um", 0.0) if window.get("enabled") else 0.0
    cmds = [
        f"/b7/det/crystalXYmm {det['crystal']['size_xy_mm']}",
        f"/b7/det/crystalThickMm {det['crystal']['thickness_mm']}",
        f"/b7/det/electrodeXYmm {det['electrodes']['size_xy_mm']}",
        f"/b7/det/electrodeAuNm {layers.get('Au', 0.0)}",
        f"/b7/det/electrodeCrNm {layers.get('Cr', 0.0)}",
        f"/b7/det/deadFrontUm {det['dead_layers']['front_um']}",
        f"/b7/det/deadBackUm {det['dead_layers']['back_um']}",
        f"/b7/det/deadLateralUm {det['dead_layers']['lateral_um']}",
        f"/b7/det/carrierMat {det['carrier']['material']}",
        f"/b7/det/carrierThickMm {det['carrier']['thickness_mm']}",
        f"/b7/det/frontWallMm {det['housing']['front_wall_mm']}",
        f"/b7/det/sideWallMm {det['housing']['side_wall_mm']}",
        f"/b7/det/backWallMm {det['housing']['back_wall_mm']}",
        f"/b7/det/innerGapMm {det['housing']['inner_gap_mm']}",
        f"/b7/det/windowMat {window.get('material', 'G4_MYLAR')}",
        f"/b7/det/windowThickUm {window_thick}",
        f"/b7/det/worldMat {det['world']['material']}",
        f"/b7/det/stepLimitUm {det['simulation']['step_limit_um']}",
    ]
    return cmds


def beam_half_size_mm(det: dict) -> float:
    """Half-side of the source square: housing footprint half-width + margin.

    Mirrors B7DetectorConstruction: interior XY = crystal XY + 9 mm,
    housing XY = interior + 2 * side wall.
    """
    half_housing = (det["crystal"]["size_xy_mm"] + 9.0) / 2.0 + det["housing"][
        "side_wall_mm"
    ]
    return half_housing + det["simulation"]["beam_margin_mm"]
