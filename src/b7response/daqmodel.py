"""PicoDAQ pulse analysis reproduced on synthesized capture windows.

Mirrors picodaq_v2.4 core/analysis.hpp: trigger at a threshold crossing;
height = magnitude of the extreme sample after the first crossing; ToT
between the first and second crossing with merge_ns joining quick
re-crossings; pile-up = another crossing after the first pulse or the window
already above threshold at its start; the scope is dead for the capture
window (pre + post) plus re-arm.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class DaqSettings:
    trigger_mv: float
    pre_trigger_ns: float
    post_trigger_ns: float
    sample_interval_ns: float
    merge_ns: float
    rearm_ns: float
    gain_mv_per_mev: float
    noise_sigma_mv: float

    @classmethod
    def from_yaml(cls, cfg: dict) -> "DaqSettings":
        return cls(
            trigger_mv=cfg["trigger_mv"],
            pre_trigger_ns=cfg["pre_trigger_ns"],
            post_trigger_ns=cfg["post_trigger_ns"],
            sample_interval_ns=cfg["sample_interval_ns"],
            merge_ns=cfg["merge_ns"],
            rearm_ns=cfg["rearm_ns"],
            gain_mv_per_mev=cfg["gain_mv_per_mev"],
            noise_sigma_mv=cfg["noise_sigma_mv"],
        )

    @property
    def window_ns(self) -> float:
        return self.pre_trigger_ns + self.post_trigger_ns

    @property
    def dead_ns(self) -> float:
        return self.window_ns + self.rearm_ns


@dataclass
class WindowResult:
    triggered: bool
    crossing_index: int = -1
    height_mv: float = 0.0
    tot_ns: float = 0.0
    pileup: bool = False


def analyze_window(v: np.ndarray, daq: DaqSettings) -> WindowResult:
    """Run the PicoDAQ analysis on one sampled window (mV)."""
    thr = daq.trigger_mv
    above = v >= thr
    if not above.any():
        return WindowResult(triggered=False)

    start_above = bool(above[0])
    # First upward crossing (or sample 0 if the window starts above).
    if start_above:
        c0 = 0
    else:
        ups = np.flatnonzero(above[1:] & ~above[:-1]) + 1
        if len(ups) == 0:
            return WindowResult(triggered=False)
        c0 = int(ups[0])

    height = float(v[c0:].max())

    # ToT with merge: walk crossings, joining re-crossings within merge_ns.
    merge_samples = int(round(daq.merge_ns / daq.sample_interval_ns))
    i = c0
    end = i
    n = len(v)
    while True:
        # Find the falling edge from `end`.
        below = np.flatnonzero(~above[end:])
        if len(below) == 0:
            end = n
            break
        fall = end + int(below[0])
        # Re-crossing within merge_ns joins the pulse.
        seg = above[fall : fall + merge_samples + 1]
        re = np.flatnonzero(seg)
        if len(re) == 0:
            end = fall
            break
        end = fall + int(re[0])
    tot_ns = (end - c0) * daq.sample_interval_ns

    # Pile-up: window already above threshold at start, or another upward
    # crossing after the (merged) pulse ends.
    pileup = start_above
    if end < n - 1:
        later_ups = np.flatnonzero(above[end + 1 :] & ~above[end:-1])
        if len(later_ups):
            pileup = True

    return WindowResult(True, c0, height, tot_ns, pileup)
