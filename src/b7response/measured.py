"""Task 9: measured PicoDAQ runs - import, load, alpha-peak fit, gain trend.

Loader conventions follow the existing diamond_response.compare: the stored
energy axis assumed 100 mV/MeV and is rescaled by assumed/true; the last ADC
bin collects overflow and is dropped; rebinning is by bin index.
"""

from __future__ import annotations

import csv
import json
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np

DEFAULT_MV_PER_MEV = 100.0
SPECTRUM_KEYS = {
    "energy": "channel a_spectrum_energy [MeV]",
    "amplitude": "channel a_spectrum_amplitude [mV]",
    "counts": "channel a_spectrum_counts",
    "rate_time": "channel a_rate_time [s]",
    "rate_total": "channel a_rate_total counts",
    "rate_roi": "channel a_rate_roi counts",
}


def import_runs(
    src_root: str | Path,
    dest_root: str | Path = "data/measured",
    runs: list[str] | None = None,
) -> Path:
    """Copy measured runs into the repository and rebuild index.csv."""
    src_root, dest_root = Path(src_root), Path(dest_root)
    dest_root.mkdir(parents=True, exist_ok=True)
    names = runs or sorted(
        p.name for p in src_root.iterdir()
        if (p / "all_datasets.npz").exists() and (p / "metadata.json").exists()
    )
    for name in names:
        dest = dest_root / name
        dest.mkdir(exist_ok=True)
        for fn in ("all_datasets.npz", "metadata.json"):
            src = src_root / name / fn
            if not src.exists():
                raise FileNotFoundError(src)
            if not (dest / fn).exists() or src.stat().st_size != (dest / fn).stat().st_size:
                shutil.copy2(src, dest / fn)
    return rebuild_index(dest_root)


def rebuild_index(dest_root: str | Path = "data/measured") -> Path:
    dest_root = Path(dest_root)
    rows = []
    for run_dir in sorted(p for p in dest_root.iterdir() if p.is_dir()):
        meta = json.loads((run_dir / "metadata.json").read_text())
        duration = float(meta.get("duration [s]", 0.0))
        with np.load(run_dir / "all_datasets.npz") as z:
            total = float(np.sum(z[SPECTRUM_KEYS["rate_total"]])) \
                if SPECTRUM_KEYS["rate_total"] in z else float("nan")
            roi = float(np.sum(z[SPECTRUM_KEYS["rate_roi"]])) \
                if SPECTRUM_KEYS["rate_roi"] in z else float("nan")
        roi_window = meta.get("channel a_roi [mV]", [float("nan")] * 2)
        rows.append({
            "name": run_dir.name,
            "start": meta.get("start time", ""),
            "duration_s": round(duration, 1),
            "trigger_mv": meta.get("channel a_trigger [mV]", ""),
            "roi_lo_mv": round(float(roi_window[0]), 2),
            "roi_hi_mv": round(float(roi_window[1]), 2),
            "mean_rate_cps": round(total / duration, 4) if duration else "",
            "roi_rate_cps": round(roi / duration, 5) if duration else "",
            "notes": " ".join(str(meta.get("rosy notes", "")).split()),
        })
    index = dest_root / "index.csv"
    with open(index, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return index


@dataclass
class MeasuredRun:
    name: str
    amplitude_mv: np.ndarray  # per ADC bin, overflow bin dropped
    counts: np.ndarray
    duration_s: float
    trigger_mv: float
    roi_mv: tuple[float, float]
    notes: str

    @property
    def mean_rate_cps(self) -> float:
        return float(self.counts.sum()) / self.duration_s


def load_run(run_dir: str | Path) -> MeasuredRun:
    run_dir = Path(run_dir)
    meta = json.loads((run_dir / "metadata.json").read_text())
    with np.load(run_dir / "all_datasets.npz") as z:
        amp = np.asarray(z[SPECTRUM_KEYS["amplitude"]], float)
        counts = np.asarray(z[SPECTRUM_KEYS["counts"]], float)
    roi = meta.get("channel a_roi [mV]", [np.nan, np.nan])
    return MeasuredRun(
        name=run_dir.name,
        amplitude_mv=amp[:-1],  # the last ADC bin collects overflow
        counts=counts[:-1],
        duration_s=float(meta["duration [s]"]),
        trigger_mv=float(meta.get("channel a_trigger [mV]", 0.0)),
        roi_mv=(float(roi[0]), float(roi[1])),
        notes=str(meta.get("rosy notes", "")),
    )


def rebin_to_mev(
    run: MeasuredRun,
    dep_edges: np.ndarray,
    mv_per_mev: float = DEFAULT_MV_PER_MEV,
    assumed_mv_per_mev: float = DEFAULT_MV_PER_MEV,
) -> np.ndarray:
    """Counts on dep_edges (MeV); stored axis rescaled by assumed/true."""
    energy = run.amplitude_mv / assumed_mv_per_mev * (assumed_mv_per_mev / mv_per_mev)
    index = np.searchsorted(dep_edges, energy, side="right") - 1
    keep = (index >= 0) & (index < len(dep_edges) - 1)
    return np.bincount(index[keep], weights=run.counts[keep],
                       minlength=len(dep_edges) - 1)


def fit_alpha_peak(
    run: MeasuredRun,
    search_mv: tuple[float, float] = (700.0, 950.0),
) -> dict | None:
    """Gaussian fit of the DT (n,alpha0) peak (~829 mV at nominal gain).

    Iterative +-1.5 sigma window; None if there is no usable peak.
    """
    amp, cnt = run.amplitude_mv, run.counts
    sel = (amp >= search_mv[0]) & (amp <= search_mv[1])
    if cnt[sel].sum() < 100:
        return None
    centroid = float(amp[sel][np.argmax(cnt[sel])])
    sigma = 20.0
    from scipy.optimize import curve_fit

    def gauss(x, a, mu, s, b):
        return a * np.exp(-0.5 * ((x - mu) / s) ** 2) + b

    for _ in range(4):
        win = (amp > centroid - 2.5 * sigma) & (amp < centroid + 2.5 * sigma)
        if win.sum() < 8:
            return None
        try:
            popt, pcov = curve_fit(
                gauss, amp[win], cnt[win],
                p0=[cnt[win].max(), centroid, sigma, np.median(cnt[win])],
                maxfev=5000,
            )
        except RuntimeError:
            return None
        a, centroid, sigma, b = popt
        sigma = abs(sigma)
        if a <= 0 or not (search_mv[0] < centroid < search_mv[1]) or sigma > 100:
            return None
    peak_counts = a * sigma * np.sqrt(2 * np.pi) / np.diff(amp).mean()
    return {
        "centroid_mv": round(float(centroid), 2),
        "centroid_err_mv": round(float(np.sqrt(pcov[1, 1])), 2),
        "sigma_mv": round(float(sigma), 2),
        "sigma_err_mv": round(float(np.sqrt(pcov[2, 2])), 2),
        "peak_counts": round(float(peak_counts), 0),
    }


def gain_trend(
    measured_root: str | Path = "data/measured",
    out_dir: str | Path | None = None,
    alpha_peak_mev: float = 8.299,
) -> dict:
    """Alpha-peak centroid and width vs mean rate over all runs with a peak.

    Writes gain_trend.csv (+ plot) and returns the fitted gain function
    gain(rate) = g0 + g1 * rate and the resolution at the alpha peak.
    """
    measured_root = Path(measured_root)
    rows = []
    for run_dir in sorted(p for p in measured_root.iterdir() if p.is_dir()):
        try:
            run = load_run(run_dir)
        except Exception:
            continue
        fit = fit_alpha_peak(run)
        if fit is None:
            continue
        rows.append({"name": run.name, "mean_rate_cps": round(run.mean_rate_cps, 3),
                     **fit})
    if not rows:
        raise RuntimeError(f"no run under {measured_root} shows a usable alpha peak")

    rate = np.array([r["mean_rate_cps"] for r in rows])
    cen = np.array([r["centroid_mv"] for r in rows])
    cen_err = np.maximum([r["centroid_err_mv"] for r in rows], 0.1)
    sig = np.array([r["sigma_mv"] for r in rows])
    w = 1.0 / cen_err**2
    if len(rows) > 1 and np.ptp(rate) > 0:
        g1, g0 = np.polyfit(rate, cen, 1, w=w)
    else:
        g0, g1 = float(np.average(cen, weights=w)), 0.0

    gain0 = g0 / alpha_peak_mev  # mV/MeV at zero rate
    sigma_mv = float(np.average(sig, weights=w))
    result = {
        "runs": rows,
        "alpha_peak_mev": alpha_peak_mev,
        "gain_mv_per_mev_at_zero_rate": round(float(gain0), 3),
        "gain_slope_mv_per_cps": round(float(g1 / alpha_peak_mev), 6),
        "sigma_mv_at_peak": round(sigma_mv, 2),
        "resolution_relative_at_peak": round(sigma_mv / float(np.average(cen, weights=w)), 5),
        "note": ("one peak constrains one resolution point; with_resolution"
                 " defaults: noise_kev=0, relative=resolution_relative_at_peak"),
    }
    if out_dir:
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(out_dir / "gain_trend.csv", "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        (out_dir / "gain_trend.json").write_text(json.dumps(result, indent=2))
        _plot_gain_trend(rate, cen, sig, g0, g1, out_dir)
    return result


def _plot_gain_trend(rate, cen, sig, g0, g1, out_dir: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "serif", "axes.grid": True})
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 7), sharex=True)
    ax1.plot(rate, cen, "o")
    xs = np.linspace(0, max(rate) * 1.05, 50)
    ax1.plot(xs, g0 + g1 * xs, "-", label=f"fit: {g0:.1f} + {g1:.3g} x rate")
    ax1.set_ylabel("alpha-peak centroid [mV]")
    ax1.legend()
    ax2.plot(rate, sig, "s")
    ax2.set_xlabel("mean total rate [counts/s]")
    ax2.set_ylabel("peak sigma [mV]")
    fig.tight_layout()
    fig.savefig(out_dir / "gain_trend.png", dpi=150)
    plt.close(fig)
