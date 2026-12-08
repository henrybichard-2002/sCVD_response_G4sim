"""Pulse templates for the Cx-L output: analytic or from a measured trace."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class PulseTemplate:
    """Sampled unipolar pulse shape, peak normalised to 1.0."""

    dt_ns: float
    samples: np.ndarray  # v(k * dt_ns), max = 1.0
    peak_offset_ns: float  # time of the peak after pulse start
    area_ns: float  # integral in ns (for the AC-coupling baseline)

    @property
    def extent_ns(self) -> float:
        return len(self.samples) * self.dt_ns

    def value_at(self, t_ns: np.ndarray | float) -> np.ndarray:
        """Template value at time t_ns after pulse start (0 outside)."""
        t = np.atleast_1d(np.asarray(t_ns, float))
        idx = np.floor(t / self.dt_ns).astype(int)
        ok = (idx >= 0) & (idx < len(self.samples))
        out = np.zeros_like(t)
        out[ok] = self.samples[idx[ok]]
        return out

    @classmethod
    def analytic(
        cls,
        rise_ns: float,
        fwhm_ns: float,
        tail_ns: float,
        dt_ns: float,
        tail_fraction: float = 0.1,
    ) -> "PulseTemplate":
        """RC-CR-like shape: (1 - e^(-t/tau_r)) (w e^(-t/tau_f) + w_t e^(-t/tau_t)).

        tau_f is tuned numerically so the full width at half maximum matches
        fwhm_ns; the slow tail carries tail_fraction of the peak weight.
        """
        tau_r = max(rise_ns / 2.2, dt_ns / 10)  # 10-90% rise ~ 2.2 tau

        def shape(tau_f: float) -> np.ndarray:
            n = int(np.ceil((fwhm_ns * 10 + tail_ns * 5) / dt_ns))
            t = np.arange(n) * dt_ns
            v = (1 - np.exp(-t / tau_r)) * (
                (1 - tail_fraction) * np.exp(-t / tau_f)
                + tail_fraction * np.exp(-t / tail_ns)
            )
            return v / v.max()

        def fwhm_of(v: np.ndarray) -> float:
            above = np.flatnonzero(v >= 0.5)
            return (above[-1] - above[0] + 1) * dt_ns if len(above) else 0.0

        lo, hi = dt_ns / 10, fwhm_ns * 20
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            if fwhm_of(shape(mid)) < fwhm_ns:
                lo = mid
            else:
                hi = mid
        v = shape(np.sqrt(lo * hi))
        # Trim the negligible tail.
        keep = np.flatnonzero(v > 1e-4)
        v = v[: keep[-1] + 1] if len(keep) else v
        return cls(
            dt_ns=dt_ns,
            samples=v,
            peak_offset_ns=float(np.argmax(v)) * dt_ns,
            area_ns=float(v.sum() * dt_ns),
        )

    @classmethod
    def from_trace(cls, path: str | Path, dt_ns: float) -> "PulseTemplate":
        """Measured single-pulse trace: CSV with time_ns, voltage columns.

        Baseline (median of the first 10 %) is subtracted, polarity made
        positive, the peak normalised to 1, and the trace resampled to dt_ns.
        """
        raw = np.loadtxt(path, delimiter=",")
        t, v = raw[:, 0], raw[:, 1]
        v = v - np.median(v[: max(len(v) // 10, 1)])
        if abs(v.min()) > abs(v.max()):
            v = -v
        v = v / v.max()
        start = np.flatnonzero(v > 0.01)[0]
        t = t[start:] - t[start]
        v = v[start:]
        grid = np.arange(0, t[-1], dt_ns)
        s = np.interp(grid, t, v)
        s = np.clip(s, 0, None)
        return cls(
            dt_ns=dt_ns,
            samples=s,
            peak_offset_ns=float(np.argmax(s)) * dt_ns,
            area_ns=float(s.sum() * dt_ns),
        )

    @classmethod
    def from_yaml(cls, cfg: dict, dt_ns: float) -> "PulseTemplate":
        if cfg.get("kind") == "analytic":
            return cls.analytic(
                rise_ns=cfg["rise_ns"],
                fwhm_ns=cfg["fwhm_ns"],
                tail_ns=cfg["tail_ns"],
                dt_ns=dt_ns,
            )
        if cfg.get("kind") == "measured":
            return cls.from_trace(cfg["trace_file"], dt_ns)
        raise ValueError(f"unknown template kind {cfg.get('kind')!r}")
