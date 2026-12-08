import numpy as np
import pytest

from b7response.components import build_components, pick_matrix, spectrum_weights
from b7response.matrix import ResponseMatrix


def flat_rm(emin, emax, n_inc, eff_per_col=0.001):
    inc = np.linspace(emin, emax, n_inc + 1)
    dep = np.linspace(0.0, 16.0, 161)
    m = np.zeros((160, n_inc))
    m[10, :] = eff_per_col  # all response in one deposited bin
    return ResponseMatrix(inc, dep, m, 0.1 * m, np.full(n_inc, 1000),
                          2.56, {})


def test_gaussian_weights_centred():
    edges = np.linspace(1.0, 16.0, 601)
    w = spectrum_weights({"kind": "gaussian", "mean_mev": 14.1, "sigma_mev": 0.3},
                         edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    assert np.isclose(w.sum(), 1.0, atol=1e-6)
    assert abs(centers[np.argmax(w)] - 14.1) < 0.05


def test_lines_weights():
    edges = np.linspace(0.1, 3.0, 117)
    w = spectrum_weights(
        {"kind": "lines", "lines_mev": [0.844, 2.754], "intensities": [2.0, 1.0]},
        edges)
    assert np.isclose(w.sum(), 3.0)
    assert np.count_nonzero(w) == 2


def test_kramers_filter_suppresses_soft_end():
    edges = np.linspace(0.001, 0.100, 100)
    unfiltered = spectrum_weights({"kind": "kramers", "endpoint_kev": 90.0}, edges)
    filtered = spectrum_weights(
        {"kind": "kramers", "endpoint_kev": 90.0,
         "filter": {"material": "G4_Al", "thickness_mm": 1.0}}, edges)
    assert filtered[2] / unfiltered[2] < 1e-6   # ~3.5 keV: opaque
    assert filtered[-30] / unfiltered[-30] > 0.5  # ~60 keV: mostly through
    assert np.isclose(unfiltered[-1], 0.0)  # above endpoint


def test_pick_matrix_by_particle_and_range():
    mats = {"neutron": flat_rm(1, 16, 600), "gamma": flat_rm(0.1, 3, 116),
            "xray": flat_rm(0.001, 0.1, 99)}
    assert pick_matrix({"particle": "neutron"}, mats) is mats["neutron"]
    assert pick_matrix(
        {"particle": "gamma", "spectrum": {"kind": "kramers", "endpoint_kev": 90}},
        mats) is mats["xray"]
    assert pick_matrix(
        {"particle": "gamma",
         "spectrum": {"kind": "lines", "lines_mev": [1.779], "intensities": [1]}},
        mats) is mats["gamma"]


def test_build_components_rate_from_fluence():
    mats = {"neutron": flat_rm(1, 16, 600, eff_per_col=0.001)}
    cfg = {"components": [{
        "name": "dt", "particle": "neutron",
        "spectrum": {"kind": "gaussian", "mean_mev": 14.1, "sigma_mev": 0.3},
        "fluence_rate_cm2_s": 1.0e4,
    }]}
    comps, info = build_components(cfg, mats)
    # Every column has efficiency 0.001 cm^2, so the fold too; rate = 1e4*1e-3.
    assert np.isclose(info["dt"]["efficiency_cm2"], 0.001)
    assert np.isclose(comps[0].rate_hz, 10.0)
    dep = comps[0].sample_deposits_mev(100, np.random.default_rng(0))
    assert np.all((dep >= 1.0) & (dep < 1.1))  # the single filled dep bin
