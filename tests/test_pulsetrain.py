"""Pulse-train model unit tests, incl. validation check 6 (design section 7)."""

import numpy as np
import pytest

from b7response.daqmodel import DaqSettings, analyze_window
from b7response.pulse import PulseTemplate
from b7response.pulsetrain import Component, simulate

DAQ = DaqSettings(
    trigger_mv=50.0,
    pre_trigger_ns=512.0,
    post_trigger_ns=1536.0,
    sample_interval_ns=0.8,
    merge_ns=32.0,
    rearm_ns=1000.0,
    gain_mv_per_mev=100.0,
    noise_sigma_mv=2.0,
)


@pytest.fixture(scope="module")
def template():
    return PulseTemplate.analytic(rise_ns=2.0, fwhm_ns=10.0, tail_ns=25.0, dt_ns=0.8)


def fixed_sampler(edep_mev: float):
    return lambda n, rng: np.full(n, edep_mev)


def test_template_shape(template):
    assert np.isclose(template.samples.max(), 1.0)
    v = template.samples
    above = np.flatnonzero(v >= 0.5)
    fwhm = (above[-1] - above[0] + 1) * template.dt_ns
    assert abs(fwhm - 10.0) < 1.6  # within two samples
    assert template.area_ns > 10.0


def test_analyze_window_single_pulse(template):
    n = int(DAQ.window_ns / DAQ.sample_interval_ns)
    v = np.zeros(n)
    k0 = int(DAQ.pre_trigger_ns / DAQ.sample_interval_ns)
    v[k0 : k0 + len(template.samples)] = 500.0 * template.samples[: n - k0]
    res = analyze_window(v, DAQ)
    assert res.triggered and not res.pileup
    assert np.isclose(res.height_mv, 500.0, rtol=0.01)
    assert 0 < res.tot_ns < 200.0


def test_analyze_window_pileup_second_pulse(template):
    n = int(DAQ.window_ns / DAQ.sample_interval_ns)
    v = np.zeros(n)
    k0 = int(DAQ.pre_trigger_ns / DAQ.sample_interval_ns)
    for k in (k0, k0 + 800):  # 640 ns apart: well past merge
        v[k : k + len(template.samples)] += 300.0 * template.samples[: n - k]
    res = analyze_window(v, DAQ)
    assert res.triggered and res.pileup


def test_analyze_window_start_above_is_pileup():
    v = np.full(100, 80.0)
    res = analyze_window(v, DAQ)
    assert res.triggered and res.pileup


def test_check6_low_rate_matches_single_event(template):
    """Design check 6, part 1: at ~20 c/s the recorded spectrum equals the
    single-event spectrum and the pile-up fraction is < 1e-3."""
    comp = Component("alpha", 20.0, fixed_sampler(5.0))  # 500 mV pulses
    res = simulate([comp], DAQ, template, duration_s=50.0,
                   rng=np.random.default_rng(1))
    n = len(res.triggers)
    assert abs(n - 1000) < 5 * np.sqrt(1000)
    assert res.pileup_fraction < 1e-3
    assert res.deadtime_fraction < 1e-3
    # Heights match the isolated-pulse amplitudes to the noise plus the
    # sampling-phase quantisation of the peak (~1 % of the amplitude).
    h = res.triggers["height_mv"]
    assert abs(np.median(h) - 500.0) < 5.0
    assert h.std() < 10.0
    assert np.isclose(np.median(res.single_event_heights_mv), 500.0)


def test_check6_high_rate_poisson_expectations(template):
    """Design check 6, part 2: dead-time and pile-up follow the
    non-paralyzable Poisson expectations for a synthetic pulse."""
    lam = 50_000.0
    comp = Component("x", lam, fixed_sampler(2.0))  # 200 mV, all trigger
    res = simulate([comp], DAQ, template, duration_s=0.2,
                   rng=np.random.default_rng(2))
    d_block = (DAQ.post_trigger_ns + DAQ.rearm_ns) * 1e-9
    m_expected = lam / (1.0 + lam * d_block)  # triggers per second
    m = len(res.triggers) / res.duration_s
    assert abs(m - m_expected) / m_expected < 0.05
    # Reported dead-time fraction counts pre+post+rearm per capture.
    dt_expected = m * (DAQ.pre_trigger_ns + DAQ.post_trigger_ns + DAQ.rearm_ns) * 1e-9
    assert abs(res.deadtime_fraction - dt_expected) / dt_expected < 0.10
    # Pile-up: at least every capture with an extra arrival in its post
    # window; bounded above by an arrival anywhere in pre+post+tails.
    p_lo = 1.0 - np.exp(-lam * DAQ.post_trigger_ns * 1e-9)
    p_hi = 1.0 - np.exp(-lam * 1.5 * (DAQ.window_ns) * 1e-9)
    assert p_lo * 0.8 < res.pileup_fraction < p_hi * 1.2


def test_ac_coupling_shifts_baseline_down(template):
    # DC balance: mean baseline = -(rate x amplitude x template area), here
    # 2e5 Hz x 300 mV x ~20 ns = -1.2 mV. Same seed pairs the two runs.
    comp = Component("x", 200_000.0, fixed_sampler(3.0))
    res_dc = simulate([comp], DAQ, template, duration_s=0.1,
                      rng=np.random.default_rng(3))
    res_ac = simulate([comp], DAQ, template, duration_s=0.1, ac_tau_us=10.0,
                      rng=np.random.default_rng(3))
    h_dc = np.median(res_dc.triggers["height_mv"])
    h_ac = np.median(res_ac.triggers["height_mv"])
    assert 0.6 < h_dc - h_ac < 2.5  # undershoot pulls later pulses down


def test_gain_function_scales_heights(template):
    comp = Component("x", 20.0, fixed_sampler(5.0))
    res = simulate([comp], DAQ, template, duration_s=20.0,
                   gain_function=lambda rate: 0.9,
                   rng=np.random.default_rng(4))
    assert abs(np.median(res.triggers["height_mv"]) - 450.0) < 5.0
