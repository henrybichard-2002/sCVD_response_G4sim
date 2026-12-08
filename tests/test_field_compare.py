"""Plumbing test for field_compare: synthetic field events vs pulse-train."""

import json
from pathlib import Path

import numpy as np

from b7response.daqmodel import DaqSettings
from b7response.events import EVENT_DTYPE
from b7response.field import field_compare
from b7response.matrix import ResponseMatrix
from b7response.pulse import PulseTemplate

DAQ = DaqSettings(
    trigger_mv=50.0, pre_trigger_ns=512.0, post_trigger_ns=1536.0,
    sample_interval_ns=0.8, merge_ns=32.0, rearm_ns=1000.0,
    gain_mv_per_mev=100.0, noise_sigma_mv=2.0,
)


def _toy_matrix(dep_mev: float, eff: float) -> ResponseMatrix:
    inc = np.linspace(1.0, 16.0, 601)
    dep = np.linspace(0.0, 16.0, 1601)
    m = np.zeros((1600, 600))
    j = int(dep_mev / 0.01)
    m[j, :] = eff
    return ResponseMatrix(inc, dep, m, 0.0 * m, np.full(600, 1), 1.0, {})


def test_field_compare_roundtrip(tmp_path: Path):
    live_time = 5.0
    rate = 200.0
    rng = np.random.default_rng(7)
    n = rng.poisson(rate * live_time)
    rec = np.zeros(n, dtype=EVENT_DTYPE)
    rec["edep_kev"] = 5000.0  # 5 MeV -> 500 mV
    rec["time_ns"] = np.sort(rng.uniform(0, live_time * 1e9, n))
    rec["flags"] = 1 << 8  # component 0
    events = tmp_path / "events"
    events.mkdir()
    rec.tofile(events / "field.bin")
    (events / "field.json").write_text(json.dumps({
        "format": "b7events-v1", "record_bytes": 20, "fields": [],
        "mode": "field", "particle": "mixed", "emin_mev": 0, "emax_mev": 0,
        "histories": n, "n_events": n, "beam_area_cm2": 1.0,
        "geometry_hash": "x", "physics_list": "t", "hp_library": "t",
        "seed": 1, "version": "0.1.0"}))
    (tmp_path / "report").mkdir()
    (tmp_path / "report" / "summary.json").write_text(json.dumps({
        "live_time_s": live_time, "total_rate_hz": rate}))
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "components.yaml").write_text(
        "components:\n"
        "  - name: dt\n"
        "    particle: neutron\n"
        "    spectrum: {kind: gaussian, mean_mev: 14.1, sigma_mev: 0.3}\n"
        f"    rate_hz: {rate}\n"
    )

    template = PulseTemplate.analytic(2.0, 10.0, 25.0, DAQ.sample_interval_ns)
    # Matrix puts every deposit at 5 MeV: both routes see 500 mV pulses.
    out = tmp_path / "cmp.npz"
    report = field_compare(
        tmp_path, {"neutron": _toy_matrix(5.0, 1e-3)}, DAQ, template, seed=11,
        out_npz=out)
    assert abs(report["triggers_field"] - n) <= 2
    expected_train = rate * live_time
    assert abs(report["triggers_train"] - expected_train) < 5 * np.sqrt(expected_train)
    # A knife-edge spectrum migrates counts across bin edges, so chi2 is not
    # meaningful here; compare the peak-window totals instead.
    with np.load(out) as f:
        edges = f["edges_mv"]
        centers = 0.5 * (edges[:-1] + edges[1:])
        win = (centers > 470) & (centers < 540)
        a = f["spectrum_field"][win].sum()
        b = f["spectrum_train"][win].sum()
    assert abs(a - b) < 5 * np.sqrt(a + b)
