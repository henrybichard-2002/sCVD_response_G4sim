"""Task 6: efficiency between pulse-height thresholds for an incident window.

All efficiencies are absolute: counts per unit fluence (cm^2). The incident
spectrum within the window is flat by default or a supplied shape; pulse-height
windows may be given in MeV or in mV with a gain.
"""

from __future__ import annotations

import numpy as np

from .matrix import ResponseMatrix


def _window_weights(edges: np.ndarray, lo: float, hi: float) -> np.ndarray:
    """Fraction of each bin inside [lo, hi] (bin-boundary-exact windows give
    0/1 weights; partial bins are weighted by overlap)."""
    left = np.maximum(edges[:-1], lo)
    right = np.minimum(edges[1:], hi)
    return np.clip(right - left, 0.0, None) / np.diff(edges)


def efficiency(
    rm: ResponseMatrix,
    ph_window_mev: tuple[float, float],
    inc_window_mev: tuple[float, float],
    spectrum: np.ndarray | None = None,
) -> tuple[float, float]:
    """Counts per unit fluence (cm^2) for a pulse-height and incident window.

    spectrum: optional weights per incident bin (any normalisation; only the
    shape inside the window matters). Default: flat in energy.
    Returns (efficiency_cm2, statistical_error_cm2).
    """
    dep_w = _window_weights(rm.dep_edges, *ph_window_mev)
    inc_w = _window_weights(rm.inc_edges, *inc_window_mev)
    widths = np.diff(rm.inc_edges)
    shape = np.ones(len(widths)) if spectrum is None else np.asarray(spectrum, float)
    w = inc_w * shape * widths
    if w.sum() <= 0:
        raise ValueError("incident window selects no bins")
    w = w / w.sum()
    eff = float(dep_w @ rm.matrix @ w)
    err = float(np.sqrt(dep_w @ (rm.error**2) @ (w**2)))
    return eff, err


def efficiency_vs_threshold(
    rm: ResponseMatrix,
    inc_window_mev: tuple[float, float],
    upper_mev: float | None = None,
    spectrum: np.ndarray | None = None,
) -> np.ndarray:
    """Efficiency (cm^2) versus lower pulse-height threshold.

    Returns an array of rows (threshold_mev, efficiency_cm2, error_cm2), one
    per deposited-bin edge below the upper bound.
    """
    hi = upper_mev if upper_mev is not None else float(rm.dep_edges[-1])
    rows = []
    for lo in rm.dep_edges[:-1]:
        if lo >= hi:
            break
        eff, err = efficiency(rm, (float(lo), hi), inc_window_mev, spectrum)
        rows.append((float(lo), eff, err))
    return np.array(rows)


def counts_to_fluence(
    counts: float,
    live_time_s: float,
    eff_cm2: float,
    eff_err_cm2: float = 0.0,
) -> dict:
    """ROI counts + live time -> fluence and fluence rate with uncertainty."""
    if counts < 0 or live_time_s <= 0 or eff_cm2 <= 0:
        raise ValueError("counts >= 0, live_time > 0 and efficiency > 0 required")
    fluence = counts / eff_cm2
    stat = np.sqrt(counts) / eff_cm2 if counts > 0 else 0.0
    sys = fluence * (eff_err_cm2 / eff_cm2)
    return {
        "fluence_cm2": fluence,
        "fluence_stat_error": stat,
        "fluence_sys_error": sys,
        "fluence_rate_cm2_s": fluence / live_time_s,
        "rate_error_cm2_s": np.hypot(stat, sys) / live_time_s,
    }


def mv_to_mev(window_mv: tuple[float, float], gain_mv_per_mev: float) -> tuple[float, float]:
    return window_mv[0] / gain_mv_per_mev, window_mv[1] / gain_mv_per_mev
