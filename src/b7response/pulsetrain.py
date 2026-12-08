"""Pulse-train model: component rates -> the spectrum the DAQ records.

Poisson arrivals over a configured duration; amplitude = deposit x gain x
gain(rate); waveforms are synthesized only in windows around candidate
triggers (never as one continuous trace); neighbours within reach superpose;
the baseline is the AC-coupled response to the whole preceding pulse history;
the PicoDAQ analysis of daqmodel runs on every captured window.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from .daqmodel import DaqSettings, analyze_window
from .matrix import ResponseMatrix
from .pulse import PulseTemplate


@dataclass
class Component:
    """One field component: a name, a pulse rate, and a deposit sampler."""

    name: str
    rate_hz: float  # rate of deposits (pulses) in the crystal
    sample_deposits_mev: Callable[[int, np.random.Generator], np.ndarray]


@dataclass
class TrainResult:
    duration_s: float
    arrivals: int
    triggers: np.ndarray  # structured: t_ns, height_mv, tot_ns, pileup, n_contrib
    deadtime_fraction: float
    pileup_fraction: float
    single_event_heights_mv: np.ndarray  # every arrival measured in isolation
    extras: dict = field(default_factory=dict)

    def spectrum(self, edges_mv: np.ndarray, which: str = "all") -> np.ndarray:
        t = self.triggers
        if which == "clean":
            h = t["height_mv"][~t["pileup"]]
        elif which == "pileup":
            h = t["height_mv"][t["pileup"]]
        else:
            h = t["height_mv"]
        counts, _ = np.histogram(h, bins=edges_mv)
        return counts


TRIGGER_DTYPE = np.dtype(
    [
        ("t_ns", "f8"),
        ("height_mv", "f4"),
        ("tot_ns", "f4"),
        ("pileup", "?"),
        ("n_contrib", "i4"),
        ("component", "i2"),
    ]
)


def matrix_sampler(
    rm: ResponseMatrix, inc_weights: np.ndarray
) -> tuple[Callable[[int, np.random.Generator], np.ndarray], float]:
    """Deposit sampler from a response matrix folded with an incident shape.

    inc_weights: per-incident-bin fluence weights (sum arbitrary). Returns the
    sampler and the absolute efficiency (cm^2): pulses per unit total fluence
    of this component, so rate_hz = fluence_rate_cm2_s * efficiency.
    """
    w = np.asarray(inc_weights, float)
    if w.sum() <= 0:
        raise ValueError("incident weights sum to zero")
    w = w / w.sum()
    dep_dist = rm.matrix @ w  # cm^2 per deposited bin
    efficiency_cm2 = float(dep_dist.sum())
    if efficiency_cm2 <= 0:
        raise ValueError("matrix column fold is empty")
    p = dep_dist / dep_dist.sum()
    edges = rm.dep_edges

    def sample(n: int, rng: np.random.Generator) -> np.ndarray:
        bins = rng.choice(len(p), size=n, p=p)
        return rng.uniform(edges[bins], edges[bins + 1])

    return sample, efficiency_cm2


def simulate(
    components: list[Component],
    daq: DaqSettings,
    template: PulseTemplate,
    duration_s: float,
    ac_tau_us: float = 0.0,
    gain_function: Callable[[float], float] | None = None,
    rng: np.random.Generator | None = None,
) -> TrainResult:
    rng = rng or np.random.default_rng()
    rates = np.array([c.rate_hz for c in components], float)
    total_rate = rates.sum()
    duration_ns = duration_s * 1e9

    n_arrivals = rng.poisson(total_rate * duration_s)
    t = np.sort(rng.uniform(0.0, duration_ns, size=n_arrivals))
    comp_idx = rng.choice(len(components), size=n_arrivals, p=rates / total_rate)
    edep_mev = np.empty(n_arrivals)
    for k, comp in enumerate(components):
        sel = comp_idx == k
        edep_mev[sel] = comp.sample_deposits_mev(int(sel.sum()), rng)

    gain = daq.gain_mv_per_mev * (gain_function(total_rate) if gain_function else 1.0)
    return process_arrivals(
        t, edep_mev * gain, comp_idx, daq, template, duration_s,
        ac_tau_us=ac_tau_us, rng=rng,
        extras={"total_rate_hz": float(total_rate), "gain_mv_per_mev": gain},
    )


def process_arrivals(
    t: np.ndarray,
    amp_mv: np.ndarray,
    comp_idx: np.ndarray,
    daq: DaqSettings,
    template: PulseTemplate,
    duration_s: float,
    ac_tau_us: float = 0.0,
    rng: np.random.Generator | None = None,
    extras: dict | None = None,
) -> TrainResult:
    """DAQ response to a given arrival list (times ns, amplitudes mV, sorted
    by time). Used by simulate() and, with true GEANT4 event times, by
    field-compare."""
    rng = rng or np.random.default_rng()
    t = np.asarray(t, float)
    amp_mv = np.asarray(amp_mv, float)
    comp_idx = np.asarray(comp_idx)
    n_arrivals = len(t)
    duration_ns = duration_s * 1e9

    # AC-coupling baseline just before each arrival: b_k = -(1/tau) *
    # sum_{j<k} S_j exp(-(t_k - t_j)/tau), S_j = amplitude x template area.
    tau_ns = ac_tau_us * 1e3
    baseline = np.zeros(n_arrivals)
    if tau_ns > 0 and n_arrivals:
        s_over_tau = amp_mv * template.area_ns / tau_ns
        acc = 0.0
        prev_t = t[0]
        for k in range(n_arrivals):
            acc *= np.exp(-(t[k] - prev_t) / tau_ns)
            baseline[k] = -acc
            acc += s_over_tau[k]
            prev_t = t[k]

    pre, post = daq.pre_trigger_ns, daq.post_trigger_ns
    dt = daq.sample_interval_ns
    n_window = int(round((pre + post) / dt))
    extent = template.extent_ns
    noise = daq.noise_sigma_mv

    def synthesize(t0_ns: float, j_lo: int) -> tuple[np.ndarray, int, int]:
        """Window samples starting at t0_ns; returns (v, j_first, n_contrib)."""
        grid = t0_ns + np.arange(n_window) * dt
        v = rng.normal(0.0, noise, size=n_window) if noise > 0 else np.zeros(n_window)
        while j_lo > 0 and t[j_lo - 1] > t0_ns - extent:
            j_lo -= 1
        j = j_lo
        n_contrib = 0
        while j < n_arrivals and t[j] < t0_ns + n_window * dt:
            if t[j] > t0_ns - extent:
                v += amp_mv[j] * template.value_at(grid - t[j])
                n_contrib += 1
            j += 1
        return v, j_lo, n_contrib

    triggers = []
    dead_until = -np.inf
    dead_ns_total = 0.0
    thr = daq.trigger_mv
    i = 0
    while i < n_arrivals:
        if t[i] < dead_until:
            i += 1
            continue
        # Cheap reject: this pulse plus baseline plus 5 sigma noise plus the
        # tails of earlier neighbours cannot reach the threshold.
        est = amp_mv[i] + baseline[i] + 5 * noise
        j = i - 1
        t_peak = t[i] + template.peak_offset_ns
        while j >= 0 and t[j] > t[i] - extent:
            est += amp_mv[j] * float(template.value_at(t_peak - t[j])[0])
            j -= 1
        if est < thr:
            i += 1
            continue

        v, _, _ = synthesize(t[i] - pre, i)
        b = baseline[i]
        above = np.flatnonzero(v + b >= thr)
        # The scope triggers at the first crossing at/after re-arm.
        grid_t = t[i] - pre + np.arange(n_window) * dt
        valid = above[grid_t[above] >= dead_until] if len(above) else above
        if len(valid) == 0:
            i += 1
            continue
        t_c = grid_t[valid[0]]
        v, _, n_contrib = synthesize(t_c - pre, i)
        res = analyze_window(v + b, daq)
        if res.triggered:
            triggers.append((t_c, res.height_mv, res.tot_ns, res.pileup,
                             n_contrib, comp_idx[i]))
        dead_until = t_c + post + daq.rearm_ns
        dead_ns_total += min(post + daq.rearm_ns + pre, duration_ns - t_c)
        i += 1

    trig = np.array(triggers, dtype=TRIGGER_DTYPE)
    # Isolated-pulse reference: what each arrival would measure alone.
    single = amp_mv[amp_mv >= thr]
    pile_frac = float(trig["pileup"].sum()) / len(trig) if len(trig) else 0.0
    return TrainResult(
        duration_s=duration_s,
        arrivals=n_arrivals,
        triggers=trig,
        deadtime_fraction=min(dead_ns_total / duration_ns, 1.0),
        pileup_fraction=pile_frac,
        single_event_heights_mv=single,
        extras=extras or {},
    )
