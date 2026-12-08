"""Approach 2: drive b7sim's field mode and cross-check the pulse-train model.

run_field: components YAML -> per-component CDF tables -> one b7sim run that
samples the whole mixed field with Poisson arrival times over a live time.
field_compare: pass the true timed deposits through the same DAQ model and
overlay the matrix-based pulse-train result (design check 7).
"""

from __future__ import annotations

import datetime as _dt
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np

from .components import spectrum_weights
from .config import beam_half_size_mm, detector_commands, load_yaml
from .driver import default_b7sim

FIELD_MACRO = """\
/control/verbose 0
/run/verbose 0
/process/em/fluo true
/process/em/auger true
/process/em/pixe true
/process/had/particle_hp/use_NRESP71_model true
/run/numberOfThreads {threads}
{det_cmds}
/b7/out/dir {events_dir}
/b7/out/prefix field
/run/initialize
/run/setCutForRegion CrystalRegion {cut_um} um
/b7/gun/mode field
/b7/gun/halfSizeMm {half_size:.3f}
/b7/gun/z0Mm -50.0
/b7/gun/direction 0 0 1
/b7/gun/liveTimeS {live_time}
{component_cmds}
/random/setSeeds {seed} 1
/run/beamOn {histories}
"""


def _spectrum_grid(spec: dict) -> np.ndarray:
    kind = spec["kind"]
    if kind == "gaussian":
        m, s = spec["mean_mev"], spec["sigma_mev"]
        return np.linspace(max(m - 6 * s, 1e-4), m + 6 * s, 1201)
    if kind == "lines":
        edges: list[float] = []
        for e in sorted(spec["lines_mev"]):
            edges += [e - 1e-6, e + 1e-6]
        return np.array(edges)
    if kind == "kramers":
        return np.linspace(1e-3, spec["endpoint_kev"] / 1e3, 1201)
    if kind == "tabulated":
        tab = np.loadtxt(spec["file"], delimiter=",")
        return np.asarray(tab[:, 0], float)
    raise ValueError(f"unknown spectrum kind {kind!r}")


def write_cdf_table(spec: dict, path: Path) -> None:
    edges = _spectrum_grid(spec)
    w = spectrum_weights(spec, edges)
    cdf = np.cumsum(w)
    if cdf[-1] <= 0:
        raise ValueError(f"spectrum {spec} has zero weight")
    cdf = cdf / cdf[-1]
    # Table rows are (upper bin edge, cdf); prepend the lower edge at 0.
    rows = np.column_stack([edges, np.concatenate([[0.0], cdf])])
    np.savetxt(path, rows, fmt="%.8g")


def run_field(
    components_yaml: str | Path,
    detector_yaml: str | Path,
    run_dir: str | Path,
    b7sim: str | Path | None = None,
    threads: int = 0,
    live_time_s: float | None = None,
    seed: int = 20261208,
) -> Path:
    cfg = load_yaml(components_yaml)
    det = load_yaml(detector_yaml)
    repo_root = Path(__file__).resolve().parents[2]
    b7sim = Path(b7sim) if b7sim else default_b7sim(repo_root)
    if threads <= 0:
        import os

        threads = os.cpu_count() or 1
    live_time = live_time_s or cfg.get("live_time_s", 60.0)

    run_dir = Path(run_dir)
    for sub in ("config", "logs", "events", "plots", "report"):
        (run_dir / sub).mkdir(parents=True, exist_ok=True)
    shutil.copy(components_yaml, run_dir / "config" / Path(components_yaml).name)
    shutil.copy(detector_yaml, run_dir / "config" / Path(detector_yaml).name)

    half_size = beam_half_size_mm(det)
    beam_area = (2 * half_size / 10.0) ** 2
    comp_cmds = []
    rates = {}
    for c in cfg["components"]:
        cdf_path = run_dir / "config" / f"cdf_{c['name']}.txt"
        write_cdf_table(c["spectrum"], cdf_path)
        geom = c.get("geometry", "parallel")
        if geom == "parallel":
            if "primary_rate_hz" in c:
                rate = float(c["primary_rate_hz"])
            else:
                rate = float(c["fluence_rate_cm2_s"]) * beam_area
            geom_spec = "parallel"
        elif geom.startswith("iso_box:"):
            rate = float(c["emission_rate_hz"])
            geom_spec = geom
        else:
            raise ValueError(f"unsupported field geometry {geom!r}")
        rates[c["name"]] = rate
        comp_cmds.append(
            "/b7/gun/addComponent "
            f"{c['name']}|{c['particle']}|{rate:.6g}|{cdf_path}|{geom_spec}"
        )

    total_rate = sum(rates.values())
    rng = np.random.default_rng(seed)
    histories = int(rng.poisson(total_rate * live_time))
    if histories > 100_000_000:
        raise ValueError(
            f"{histories} primaries for {live_time} s at {total_rate:.3g} Hz; "
            "lower the live time"
        )

    macro = FIELD_MACRO.format(
        threads=threads,
        det_cmds="\n".join(detector_commands(det)),
        events_dir=run_dir / "events",
        cut_um=det["simulation"]["cut_um"],
        half_size=half_size,
        live_time=live_time,
        component_cmds="\n".join(comp_cmds),
        seed=seed,
        histories=histories,
    )
    macro_path = run_dir / "logs" / "field.mac"
    macro_path.write_text(macro)
    with open(run_dir / "logs" / "field.log", "w") as log:
        result = subprocess.run([str(b7sim), str(macro_path)], stdout=log,
                                stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise RuntimeError(f"b7sim field run failed; see {run_dir}/logs/field.log")

    (run_dir / "report" / "summary.json").write_text(json.dumps({
        "mode": "field",
        "live_time_s": live_time,
        "primary_rates_hz": rates,
        "total_rate_hz": total_rate,
        "histories": histories,
        "beam_area_cm2": beam_area,
        "finished": _dt.datetime.now().isoformat(timespec="seconds"),
    }, indent=2))
    return run_dir


def field_compare(
    field_run_dir: str | Path,
    matrices: dict,
    daq,
    template,
    ac_tau_us: float = 0.0,
    seed: int = 0,
    out_npz: str | Path | None = None,
) -> dict:
    """Design check 7: approach 2 vs approach 1 composite spectra.

    Returns a report dict; optionally writes both spectra to npz.
    """
    from .components import build_components
    from .events import read_events
    from .pulsetrain import process_arrivals, simulate

    field_run_dir = Path(field_run_dir)
    rec, side = read_events(field_run_dir / "events" / "field.bin")
    summary = json.loads((field_run_dir / "report" / "summary.json").read_text())
    live_time = summary["live_time_s"]

    order = np.argsort(rec["time_ns"])
    rec = rec[order]
    rng = np.random.default_rng(seed or None)
    res_field = process_arrivals(
        rec["time_ns"].astype(float),
        rec["edep_kev"] / 1e3 * daq.gain_mv_per_mev,
        (rec["flags"].astype(int) >> 8) & 0x7F,
        daq, template, live_time, ac_tau_us=ac_tau_us, rng=rng,
    )

    # Approach 1 with the same component definitions and live time.
    comp_yaml = next(field_run_dir.glob("config/*.yaml"))
    for p in field_run_dir.glob("config/*.yaml"):
        if "components" in load_yaml(p):
            comp_yaml = p
            break
    comps, info = build_components(load_yaml(comp_yaml), matrices)
    res_train = simulate(comps, daq, template, live_time, ac_tau_us=ac_tau_us,
                         rng=np.random.default_rng(seed + 1 if seed else None))

    edges_mv = np.arange(0.0, 1601.0, 10.0)
    s_field = res_field.spectrum(edges_mv)
    s_train = res_train.spectrum(edges_mv)
    # Chi2 over bins with enough counts in both.
    mask = (s_field + s_train) >= 10
    chi2 = float(np.sum((s_field[mask] - s_train[mask]) ** 2
                        / (s_field[mask] + s_train[mask])))
    ndof = int(mask.sum())
    report = {
        "triggers_field": int(len(res_field.triggers)),
        "triggers_train": int(len(res_train.triggers)),
        "pileup_fraction_field": res_field.pileup_fraction,
        "pileup_fraction_train": res_train.pileup_fraction,
        "chi2": round(chi2, 1),
        "ndof": ndof,
        "chi2_per_dof": round(chi2 / ndof, 2) if ndof else None,
        "component_info_train": info,
    }
    if out_npz:
        Path(out_npz).parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out_npz, edges_mv=edges_mv, spectrum_field=s_field,
                            spectrum_train=s_train, report=json.dumps(report))
    return report
