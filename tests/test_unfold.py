"""Unfolding: rebin operators, state fits, MLEM closure, h5 loading."""

import numpy as np
import pytest

from b7response.unfold import (
    GainState,
    build_forward,
    fit_states,
    load_h5_channel,
    merge_columns,
    mlem,
    overlap_rebin,
    unfold_channel,
)

H5 = "data/measured/HighPowerConditioning08122026_10mm_run.h5"
NEUTRON_NPZ = "results/matrices/response_matrix_neutron_neutron_1-16MeV_25keV.npz"


def test_overlap_rebin_conserves():
    src = np.linspace(0.0, 10.0, 101)
    dst = np.linspace(-1.0, 12.0, 27)
    T = overlap_rebin(src, dst)
    assert T.shape == (26, 100)
    np.testing.assert_allclose(T.sum(axis=0), 1.0)
    counts = np.random.default_rng(0).uniform(size=100)
    assert (T @ counts).sum() == pytest.approx(counts.sum(), rel=1e-12)


def test_merge_columns_flat_weights():
    G = merge_columns(8, 4)
    assert G.shape == (8, 2)
    np.testing.assert_allclose(G.sum(axis=0), 1.0)
    # a flat per-bin fluence of 1 in the merged bin puts 1/4 in each sub-bin
    np.testing.assert_allclose(G @ np.ones(2), 0.25)


def test_mlem_recovers_delta_plus_tail():
    rng = np.random.default_rng(1)
    A = rng.uniform(0.0, 1.0, size=(60, 20)) * 1e-4
    A[:, 12] += np.exp(-0.5 * ((np.arange(60) - 40) / 3.0) ** 2) * 1e-2
    phi_true = np.zeros(20)
    phi_true[12] = 5e6
    phi_true[:8] = 2e5
    y = A @ phi_true
    phi, info = mlem(A, y, max_iter=5000, target_chi2_ndof=1e-9)
    assert phi[12] == pytest.approx(phi_true[12], rel=0.05)
    assert phi.sum() == pytest.approx(phi_true.sum(), rel=0.05)


def test_fit_states_two_gaussians():
    x = np.arange(600.0, 900.0, 0.5)
    y = (2000 * np.exp(-0.5 * ((x - 820.0) / 12.0) ** 2)
         + 1200 * np.exp(-0.5 * ((x - 760.0) / 14.0) ** 2) + 50)

    class Fake:
        amplitude_mv = x
        counts = y

    states, info = fit_states(Fake(), (650.0, 880.0))
    assert info["model"] == "two-gaussian"
    assert states[0].gain_mv_per_mev == pytest.approx(820.0 / 8.299, rel=0.01)
    assert states[1].gain_mv_per_mev == pytest.approx(760.0 / 8.299, rel=0.01)
    assert states[0].weight == pytest.approx(
        2000 * 12 / (2000 * 12 + 1200 * 14), abs=0.05)


def test_load_h5_channel_real_file():
    run = load_h5_channel(H5, "a")
    assert run.duration_s == pytest.approx(11053.0, abs=1.0)
    assert run.trigger_mv == 50.0
    assert run.counts.sum() > 5e6
    assert run.roi_mv[0] < run.roi_mv[1]
    assert len(run.rate_time_s) == len(run.rate_total)


def test_unfold_refuses_xray():
    from b7response.matrix import ResponseMatrix

    xray = "results/matrices/response_matrix_gamma_xray_1-100keV_1keV.npz"
    with pytest.raises(ValueError, match="X-ray"):
        unfold_channel(H5, "a", {"xray": ResponseMatrix.load(xray)})


def test_forward_closure_real_matrix():
    """Fold a DT-like spectrum through the forward model and unfold it back."""
    from b7response.matrix import ResponseMatrix

    rm = ResponseMatrix.load(NEUTRON_NPZ)
    states = [GainState(90.8, 0.55, 0.02), GainState(84.8, 0.45, 0.025)]
    mv_edges = np.linspace(55.0, 835.0, 391)
    model = build_forward({"neutron": rm}, states, mv_edges, {"neutron": 4})
    edges = model.inc_edges["neutron"]
    c = 0.5 * (edges[:-1] + edges[1:])
    phi_true = 1e4 * np.exp(-0.5 * ((c - 14.05) / 0.15) ** 2)
    phi_true += np.where(c < 10.0, 300.0, 0.0)
    y = model.A @ phi_true
    phi, info = mlem(model.A, y, max_iter=1500, target_chi2_ndof=1e-9)
    dt = (c >= 13.0) & (c < 15.5)
    assert phi[dt].sum() == pytest.approx(phi_true[dt].sum(), rel=0.02)
    assert phi.sum() == pytest.approx(phi_true.sum(), rel=0.05)
