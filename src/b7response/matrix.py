"""build-matrix: per-event files -> absolute response matrix npz (+ CSV, plots).

The npz layout is the one diamond_response.ResponseMatrix.load reads:
inc_edges, dep_edges, matrix (deposited, incident), error, histories,
beam_area_cm2, stats. Units: edges MeV, matrix cm^2 per deposited bin
(pulses per unit fluence), histories per column.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .events import read_events


@dataclass
class ResponseMatrix:
    inc_edges: np.ndarray
    dep_edges: np.ndarray
    matrix: np.ndarray  # (n_dep, n_inc), cm^2
    error: np.ndarray
    histories: np.ndarray  # per column
    beam_area_cm2: float
    stats: dict

    def save(self, path: str | Path) -> None:
        np.savez_compressed(
            path,
            inc_edges=self.inc_edges,
            dep_edges=self.dep_edges,
            matrix=self.matrix,
            error=self.error,
            histories=self.histories,
            beam_area_cm2=self.beam_area_cm2,
            stats=json.dumps(self.stats),
        )

    @classmethod
    def load(cls, path: str | Path) -> "ResponseMatrix":
        with np.load(path, allow_pickle=False) as f:
            stats_raw = f["stats"]
            stats = json.loads(str(stats_raw)) if stats_raw.shape == () else {}
            return cls(
                inc_edges=f["inc_edges"],
                dep_edges=f["dep_edges"],
                matrix=f["matrix"],
                error=f["error"],
                histories=f["histories"],
                beam_area_cm2=float(f["beam_area_cm2"]),
                stats=stats,
            )

    def with_resolution(self, noise_kev: float, relative: float) -> "ResponseMatrix":
        """Gaussian smearing along the deposited axis.

        sigma(E) = sqrt(noise_kev^2 + (relative * E)^2), E in keV. Defaults are
        placeholders until gain-trend fits them to the measured 8.3 MeV alpha
        peak (Task 9).
        """
        centers_kev = 0.5 * (self.dep_edges[:-1] + self.dep_edges[1:]) * 1e3
        edges_kev = self.dep_edges * 1e3
        sigma = np.sqrt(noise_kev**2 + (relative * centers_kev) ** 2)
        sigma = np.maximum(sigma, 1e-9)
        from scipy.special import erf

        # K[i, j]: probability that a deposit in bin j is recorded in bin i.
        upper = (edges_kev[1:, None] - centers_kev[None, :]) / (
            np.sqrt(2) * sigma[None, :]
        )
        lower = (edges_kev[:-1, None] - centers_kev[None, :]) / (
            np.sqrt(2) * sigma[None, :]
        )
        kernel = 0.5 * (erf(upper) - erf(lower))
        return ResponseMatrix(
            inc_edges=self.inc_edges,
            dep_edges=self.dep_edges,
            matrix=kernel @ self.matrix,
            error=np.sqrt(kernel**2 @ self.error**2),
            histories=self.histories,
            beam_area_cm2=self.beam_area_cm2,
            stats={**self.stats, "resolution": {"noise_kev": noise_kev, "relative": relative}},
        )


def build_matrix(
    run_dir: str | Path,
    out_dir: str | Path | None = None,
    plots: bool = True,
) -> Path:
    """Build the response matrix from a completed (or partial) grid run."""
    run_dir = Path(run_dir)
    events_dir = run_dir / "events"
    sidecars = sorted(events_dir.glob("col_*.json"))
    if not sidecars:
        raise FileNotFoundError(f"no column sidecars in {events_dir}")

    run_cfg = json.loads((run_dir / "config" / "run.json").read_text())
    grid_name = Path(run_cfg["grid"]).name
    from .config import Grid

    grid = Grid.from_yaml(run_dir / "config" / grid_name)
    if grid.inc_edges is None:
        raise ValueError(
            "grid has non-contiguous columns (columns_mev); no matrix can be built"
        )

    n_dep = len(grid.dep_edges) - 1
    n_inc = grid.n_columns
    matrix = np.zeros((n_dep, n_inc))
    error = np.zeros((n_dep, n_inc))
    histories = np.zeros(n_inc, dtype=np.int64)
    beam_area = None
    geometry_hash = None
    total_events = 0
    inc_centers = 0.5 * (grid.inc_edges[:-1] + grid.inc_edges[1:])

    for sc in sidecars:
        records, side = read_events(sc.with_suffix(".bin"))
        if beam_area is None:
            beam_area = side["beam_area_cm2"]
            geometry_hash = side["geometry_hash"]
        elif side["geometry_hash"] != geometry_hash:
            raise ValueError(f"{sc}: geometry hash differs from first column")
        e_mid = 0.5 * (side["emin_mev"] + side["emax_mev"])
        j = int(np.argmin(np.abs(inc_centers - e_mid)))
        counts, _ = np.histogram(records["edep_kev"] / 1e3, bins=grid.dep_edges)
        norm = beam_area / side["histories"]
        matrix[:, j] = counts * norm
        error[:, j] = np.sqrt(counts) * norm
        histories[j] = side["histories"]
        total_events += len(records)

    rm = ResponseMatrix(
        inc_edges=grid.inc_edges,
        dep_edges=grid.dep_edges,
        matrix=matrix,
        error=error,
        histories=histories,
        beam_area_cm2=float(beam_area),
        stats={
            "grid": grid.name,
            "particle": grid.particle,
            "n_columns_filled": int(np.sum(histories > 0)),
            "total_events": int(total_events),
            "geometry_hash": geometry_hash,
        },
    )

    out_dir = Path(out_dir) if out_dir else run_dir / "matrix"
    out_dir.mkdir(parents=True, exist_ok=True)
    npz_path = out_dir / f"response_matrix_{grid.particle}_{grid.name}.npz"
    rm.save(npz_path)

    csv_path = npz_path.with_suffix(".csv")
    header = "dep_center_mev," + ",".join(f"{e:.6g}" for e in inc_centers)
    dep_centers = 0.5 * (grid.dep_edges[:-1] + grid.dep_edges[1:])
    np.savetxt(
        csv_path,
        np.column_stack([dep_centers, matrix]),
        delimiter=",",
        header=header,
        comments="",
    )

    if plots:
        _plot_matrix(rm, run_dir / "plots", grid.name)
    return npz_path


def _plot_matrix(rm: ResponseMatrix, plots_dir: Path, name: str) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "serif", "axes.grid": True})
    plots_dir.mkdir(parents=True, exist_ok=True)
    dep_centers = 0.5 * (rm.dep_edges[:-1] + rm.dep_edges[1:])
    inc_centers = 0.5 * (rm.inc_edges[:-1] + rm.inc_edges[1:])

    filled = np.flatnonzero(rm.histories > 0)
    if len(filled):
        fig, ax = plt.subplots(figsize=(8, 5))
        picks_mev = [2.45, 5.0, 10.0, 14.1]
        for e in picks_mev:
            j = filled[np.argmin(np.abs(inc_centers[filled] - e))]
            ax.step(
                dep_centers,
                rm.matrix[:, j],
                where="mid",
                label=f"$E_{{inc}}$ = {inc_centers[j]:.2f} MeV",
            )
        ax.set_yscale("log")
        ax.set_xlabel("Deposited energy [MeV]")
        ax.set_ylabel("Response [cm$^2$ / bin]")
        ax.grid(which="minor", alpha=0.3)
        ax.minorticks_on()
        ax.legend()
        fig.tight_layout()
        fig.savefig(plots_dir / f"response_lines_{name}.png", dpi=150)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6))
    with np.errstate(divide="ignore"):
        logm = np.where(rm.matrix > 0, rm.matrix, np.nan)
    pcm = ax.pcolormesh(
        rm.inc_edges,
        rm.dep_edges,
        logm,
        norm=matplotlib.colors.LogNorm(),
        shading="auto",
    )
    fig.colorbar(pcm, ax=ax, label="Response [cm$^2$ / bin]")
    ax.set_xlabel("Incident energy [MeV]")
    ax.set_ylabel("Deposited energy [MeV]")
    fig.tight_layout()
    fig.savefig(plots_dir / f"response_heatmap_{name}.png", dpi=150)
    plt.close(fig)
