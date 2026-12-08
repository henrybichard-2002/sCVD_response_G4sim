"""Reader for b7sim per-event binary output ("b7events-v1")."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

EVENT_DTYPE = np.dtype(
    [
        ("edep_kev", "<f4"),
        ("einc_kev", "<f4"),
        ("depth_um", "<f4"),
        ("time_ns", "<f4"),
        ("channel", "<i2"),
        ("flags", "<i2"),
    ]
)

CHANNEL_NAMES = {
    0: "none",
    1: "elastic",
    2: "n_alpha0",
    3: "n_3alpha",
    4: "n_p",
    5: "n_d",
    6: "other_had",
    7: "photon_em",
}


def read_events(bin_path: str | Path) -> tuple[np.ndarray, dict]:
    """Read one column/run: (records, sidecar). Sidecar is <stem>.json."""
    bin_path = Path(bin_path)
    sidecar_path = bin_path.with_suffix(".json")
    with open(sidecar_path) as f:
        sidecar = json.load(f)
    if sidecar.get("format") != "b7events-v1":
        raise ValueError(f"{sidecar_path}: unknown format {sidecar.get('format')!r}")
    records = np.fromfile(bin_path, dtype=EVENT_DTYPE)
    n_expected = sidecar.get("n_events")
    if n_expected is not None and len(records) != n_expected:
        raise ValueError(
            f"{bin_path}: {len(records)} records, sidecar says {n_expected}"
        )
    return records, sidecar
