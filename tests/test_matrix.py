import numpy as np

from b7response.matrix import ResponseMatrix, build_matrix

NPZ_KEYS = {
    "inc_edges",
    "dep_edges",
    "matrix",
    "error",
    "histories",
    "beam_area_cm2",
    "stats",
}


def test_build_matrix_layout_and_normalisation(toy_run):
    npz_path = build_matrix(toy_run, plots=False)
    with np.load(npz_path) as f:
        assert set(f.files) == NPZ_KEYS
        matrix = f["matrix"]
        histories = f["histories"]
        assert matrix.shape == (32, 3)  # (deposited, incident)
        assert np.all(histories == 10000)
        # Absolute normalisation: column sum = n_events / histories * area.
        n0 = 200  # events written for column 0 in the fixture
        assert np.isclose(matrix[:, 0].sum(), n0 / 10000 * 2.56)

    rm = ResponseMatrix.load(npz_path)
    assert rm.stats["particle"] == "neutron"
    assert rm.stats["total_events"] == 200 + 250 + 300


def test_with_resolution_spreads_a_delta_and_preserves_counts():
    dep_edges = np.linspace(0.0, 16.0, 1601)  # 10 keV bins
    matrix = np.zeros((1600, 1))
    j_peak = 829  # 8.29 MeV
    matrix[j_peak, 0] = 1.0
    rm = ResponseMatrix(
        inc_edges=np.array([13.95, 14.05]),
        dep_edges=dep_edges,
        matrix=matrix,
        error=np.zeros_like(matrix),
        histories=np.array([10000]),
        beam_area_cm2=2.56,
        stats={},
    )
    smeared = rm.with_resolution(noise_kev=50.0, relative=0.0)
    # Counts preserved (well inside the range), peak spread over ~sigma bins.
    assert np.isclose(smeared.matrix.sum(), 1.0, rtol=1e-6)
    assert smeared.matrix[j_peak, 0] < 0.1
    nonzero = np.flatnonzero(smeared.matrix[:, 0] > 1e-6)
    assert nonzero.min() < j_peak - 10 and nonzero.max() > j_peak + 10
