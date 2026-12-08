import numpy as np
import pytest

from b7response.events import read_events
from tests.conftest import write_column


def test_roundtrip(tmp_path):
    edep = np.array([100.0, 2500.0, 8290.0], dtype=np.float32)
    write_column(tmp_path, 0, edep, 13.9, 14.0)
    rec, side = read_events(tmp_path / "col_0000.bin")
    assert len(rec) == 3
    assert np.allclose(rec["edep_kev"], edep)
    assert side["histories"] == 10000
    assert side["beam_area_cm2"] == 2.56


def test_record_count_mismatch_raises(tmp_path):
    write_column(tmp_path, 0, np.array([1.0], dtype=np.float32), 13.9, 14.0)
    # Truncate the binary so the counts disagree.
    binpath = tmp_path / "col_0000.bin"
    binpath.write_bytes(b"")
    with pytest.raises(ValueError, match="records"):
        read_events(binpath)
