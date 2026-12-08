import numpy as np
import pytest

from b7response.efficiency import (
    counts_to_fluence,
    efficiency,
    efficiency_vs_threshold,
    mv_to_mev,
)
from b7response.matrix import ResponseMatrix


@pytest.fixture
def toy_rm():
    """2 incident columns, 4 deposited bins of 1 MeV; hand-checkable numbers.

    Column 0: 0.001 cm^2 in dep bin [1,2), 0.003 in [2,3).
    Column 1: 0.002 in [2,3), 0.002 in [3,4).
    """
    matrix = np.array(
        [
            [0.0, 0.0],
            [0.001, 0.0],
            [0.003, 0.002],
            [0.0, 0.002],
        ]
    )
    return ResponseMatrix(
        inc_edges=np.array([13.0, 14.0, 15.0]),
        dep_edges=np.array([0.0, 1.0, 2.0, 3.0, 4.0]),
        matrix=matrix,
        error=0.1 * matrix,
        histories=np.array([1000, 1000]),
        beam_area_cm2=2.56,
        stats={},
    )


def test_single_column_window(toy_rm):
    eff, err = efficiency(toy_rm, (2.0, 3.0), (13.0, 14.0))
    assert np.isclose(eff, 0.003)
    assert np.isclose(err, 0.0003)


def test_flat_average_over_columns(toy_rm):
    # Flat spectrum over both equal-width columns: average of 0.003 and 0.002.
    eff, _ = efficiency(toy_rm, (2.0, 3.0), (13.0, 15.0))
    assert np.isclose(eff, 0.0025)


def test_spectrum_weighting(toy_rm):
    # All weight on column 1.
    eff, _ = efficiency(toy_rm, (2.0, 3.0), (13.0, 15.0), spectrum=np.array([0.0, 1.0]))
    assert np.isclose(eff, 0.002)


def test_partial_bin_window(toy_rm):
    # Window [2.5, 3.0) takes half of dep bin [2,3).
    eff, _ = efficiency(toy_rm, (2.5, 3.0), (13.0, 14.0))
    assert np.isclose(eff, 0.0015)


def test_vs_threshold_monotone(toy_rm):
    rows = efficiency_vs_threshold(toy_rm, (13.0, 14.0))
    assert np.all(np.diff(rows[:, 1]) <= 1e-12)  # non-increasing
    assert np.isclose(rows[0, 1], 0.004)  # all counts of column 0


def test_counts_to_fluence_roundtrip(toy_rm):
    eff, err = efficiency(toy_rm, (2.0, 3.0), (13.0, 14.0))
    res = counts_to_fluence(300.0, live_time_s=60.0, eff_cm2=eff, eff_err_cm2=err)
    assert np.isclose(res["fluence_cm2"], 300.0 / 0.003)
    assert np.isclose(res["fluence_rate_cm2_s"], 300.0 / 0.003 / 60.0)
    # 300 counts -> ~5.8% stat; 10% sys from the matrix error.
    assert np.isclose(res["fluence_stat_error"], np.sqrt(300) / 0.003)


def test_mv_window(toy_rm):
    lo, hi = mv_to_mev((375.0, 1000.0), 100.0)
    assert (lo, hi) == (3.75, 10.0)
