"""b7response command-line interface."""

from __future__ import annotations

import argparse
import json
import sys


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="b7response",
        description="B7 diamond detector response matrices and pulse-train model",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("run-grid", help="drive b7sim over an incident-energy grid")
    p.add_argument("--grid", required=True)
    p.add_argument("--detector", required=True)
    p.add_argument("--run-dir", help="resume this run directory")
    p.add_argument("--runs-root", default="runs")
    p.add_argument("--b7sim", help="path to the b7sim binary")
    p.add_argument("--threads", type=int, default=0, help="0 = all cores")
    p.add_argument("--histories", type=int, help="override histories per column")
    p.add_argument("--max-columns", type=int, help="run only the first N columns")
    p.add_argument("--hp-library", help="G4PARTICLEHPDATA path (IAEA library)")

    p = sub.add_parser("build-matrix", help="events -> response matrix npz")
    p.add_argument("run_dir")
    p.add_argument("--out-dir")
    p.add_argument("--no-plots", action="store_true")

    p = sub.add_parser("efficiency", help="counts per unit fluence for windows")
    p.add_argument("--matrix", required=True, help="response matrix npz")
    p.add_argument("--inc-window", nargs=2, type=float, required=True,
                   metavar=("LO_MEV", "HI_MEV"))
    p.add_argument("--ph-window", nargs=2, type=float, metavar=("LO_MEV", "HI_MEV"))
    p.add_argument("--ph-window-mv", nargs=2, type=float, metavar=("LO_MV", "HI_MV"))
    p.add_argument("--gain", type=float, default=100.0, help="mV per MeV")
    p.add_argument("--vs-threshold", action="store_true",
                   help="also print efficiency vs lower threshold (CSV)")
    p.add_argument("--counts", type=float, help="measured ROI counts")
    p.add_argument("--live-time", type=float, help="live time in s")
    p.add_argument("--resolution", nargs=2, type=float,
                   metavar=("NOISE_KEV", "RELATIVE"),
                   help="apply Gaussian resolution before the windows")

    p = sub.add_parser("import-data", help="copy measured runs into data/measured")
    p.add_argument("--source", default="/mnt/c/Users/Romul/Analysis/DATA")
    p.add_argument("--dest", default="data/measured")
    p.add_argument("--runs", nargs="*", help="run names; default: all")

    p = sub.add_parser("gain-trend", help="alpha-peak centroid/width vs rate")
    p.add_argument("--measured", default="data/measured")
    p.add_argument("--out-dir", default="results/gain_trend")

    p = sub.add_parser("compare", help="overlay a measured run with a simulated spectrum")
    p.add_argument("run", help="measured run directory")
    p.add_argument("--sim", required=True, help="pulse-train output npz")
    p.add_argument("--gain", type=float, default=100.0, help="true mV/MeV")
    p.add_argument("--out", help="plot path (default runs/compare_<run>.png)")

    p = sub.add_parser("field-run", help="approach 2: b7sim samples the mixed field")
    p.add_argument("--components", required=True)
    p.add_argument("--detector", default="config/detector/b7_placeholder.yaml")
    p.add_argument("--run-dir", required=True)
    p.add_argument("--threads", type=int, default=0)
    p.add_argument("--live-time", type=float)
    p.add_argument("--seed", type=int, default=20261208)

    p = sub.add_parser("field-compare", help="check 7: field run vs pulse-train")
    p.add_argument("field_run_dir")
    p.add_argument("--daq", required=True)
    p.add_argument("--pulse", default="config/pulse/template_analytic.yaml")
    p.add_argument("--matrix", action="append", default=[], metavar="KIND=NPZ")
    p.add_argument("--resolution", nargs=2, type=float,
                   metavar=("NOISE_KEV", "RELATIVE"),
                   help="apply Gaussian resolution to the matrices")
    p.add_argument("--out", help="write both spectra to this npz")
    p.add_argument("--seed", type=int, default=0)

    p = sub.add_parser("pulse-train", help="rates -> recorded spectrum via DAQ model")
    p.add_argument("--components", required=True)
    p.add_argument("--daq", required=True)
    p.add_argument("--pulse", default="config/pulse/template_analytic.yaml")
    p.add_argument("--matrix", action="append", default=[],
                   metavar="KIND=NPZ", help="neutron=..., gamma=..., xray=...")
    p.add_argument("--resolution", nargs=2, type=float,
                   metavar=("NOISE_KEV", "RELATIVE"),
                   help="apply Gaussian resolution to the matrices")
    p.add_argument("--duration", type=float, help="override live_time_s")
    p.add_argument("--out", help="write spectra + pulse list npz here")
    p.add_argument("--seed", type=int, default=0)

    p = sub.add_parser("unfold", help="measured h5 -> incident flux (MLEM)")
    p.add_argument("h5", help="raw PicoDAQ .h5 file")
    p.add_argument("--channel", nargs="+", default=["a"], help="channels")
    p.add_argument("--matrix", action="append", default=[],
                   metavar="KIND=NPZ", help="neutron=..., gamma=...")
    p.add_argument("--out-dir", help="default results/unfold/<h5 stem>")
    p.add_argument("--search-mv", nargs=2, type=float,
                   metavar=("LO", "HI"), help="alpha-peak search window")
    p.add_argument("--inc-rebin", action="append", default=[],
                   metavar="KIND=K", help="merge K incident bins (default 4)")
    p.add_argument("--dep-max-mev", type=float, default=9.2,
                   help="upper end of the modelled deposit range")
    p.add_argument("--fit-lo-mv", type=float, help="default trigger + 5 mV")
    p.add_argument("--rebin", type=int, default=16, help="ADC bins per fit bin")
    p.add_argument("--max-iter", type=int, default=2000)
    p.add_argument("--bootstrap", type=int, default=30)

    p = sub.add_parser("validate", help="physics checks 1-5 on dedicated runs")
    p.add_argument("--detector", default="config/detector/b7_placeholder.yaml")
    p.add_argument("--out-dir", default="runs/validate")
    p.add_argument("--threads", type=int, default=0)
    p.add_argument("--quick", action="store_true", help="1/10 statistics")

    args = parser.parse_args(argv)

    if args.command == "run-grid":
        from .driver import run_grid

        run_dir = run_grid(
            grid_yaml=args.grid,
            detector_yaml=args.detector,
            run_dir=args.run_dir,
            runs_root=args.runs_root,
            b7sim=args.b7sim,
            threads=args.threads,
            histories=args.histories,
            max_columns=args.max_columns,
            hp_library=args.hp_library,
        )
        print(f"run complete: {run_dir}")
    elif args.command == "build-matrix":
        from .matrix import build_matrix

        npz = build_matrix(args.run_dir, out_dir=args.out_dir, plots=not args.no_plots)
        print(f"matrix written: {npz}")
    elif args.command == "efficiency":
        from .efficiency import (
            counts_to_fluence,
            efficiency,
            efficiency_vs_threshold,
            mv_to_mev,
        )
        from .matrix import ResponseMatrix

        rm = ResponseMatrix.load(args.matrix)
        if args.resolution:
            rm = rm.with_resolution(*args.resolution)
        if args.ph_window_mv:
            ph = mv_to_mev(tuple(args.ph_window_mv), args.gain)
        elif args.ph_window:
            ph = tuple(args.ph_window)
        else:
            parser.error("give --ph-window or --ph-window-mv")
        eff, err = efficiency(rm, ph, tuple(args.inc_window))
        print(f"pulse-height window: {ph[0]:.4f}-{ph[1]:.4f} MeV, "
              f"incident window: {args.inc_window[0]}-{args.inc_window[1]} MeV")
        print(f"efficiency: {eff:.4e} +- {err:.1e} cm^2")
        if args.counts is not None and args.live_time is not None:
            res = counts_to_fluence(args.counts, args.live_time, eff, err)
            print(f"fluence: {res['fluence_cm2']:.4e} cm^-2  "
                  f"rate: {res['fluence_rate_cm2_s']:.4e} +- "
                  f"{res['rate_error_cm2_s']:.1e} cm^-2 s^-1")
        if args.vs_threshold:
            print("threshold_mev,efficiency_cm2,error_cm2")
            for lo, e, s in efficiency_vs_threshold(rm, tuple(args.inc_window)):
                print(f"{lo:.3f},{e:.6e},{s:.2e}")
    elif args.command == "import-data":
        from .measured import import_runs

        index = import_runs(args.source, args.dest, runs=args.runs)
        print(f"index rebuilt: {index}")
    elif args.command == "gain-trend":
        from .measured import gain_trend

        result = gain_trend(args.measured, out_dir=args.out_dir)
        drop = {k: v for k, v in result.items() if k != "runs"}
        print(json.dumps(drop, indent=2))
        print(f"{len(result['runs'])} runs with a usable alpha peak; "
              f"details in {args.out_dir}/gain_trend.csv")
    elif args.command == "compare":
        import numpy as np

        from .measured import load_run

        run = load_run(args.run)
        with np.load(args.sim) as f:
            edges_mv = f["edges_mv"]
            sim = f["spectrum_all"].astype(float)
            sim_info = json.loads(str(f["info"]))
        sim_rate = sim / sim_info["duration_s"]
        # The measured amplitude axis is already mV; --gain only matters for
        # MeV comparisons elsewhere.
        meas_rate_density, _ = np.histogram(run.amplitude_mv, bins=edges_mv,
                                            weights=run.counts / run.duration_s)
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        plt.rcParams.update({"font.family": "serif", "axes.grid": True})
        centers = 0.5 * (edges_mv[:-1] + edges_mv[1:])
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.step(centers, meas_rate_density, where="mid",
                label=f"measured {run.name}")
        ax.step(centers, sim_rate, where="mid", label="simulated (pulse-train)")
        ax.axvspan(*run.roi_mv, alpha=0.1, label="ROI")
        ax.set_yscale("log")
        ax.set_xlabel("pulse height [mV]")
        ax.set_ylabel("rate [counts/s/bin]")
        ax.legend()
        fig.tight_layout()
        out = args.out or f"runs/compare_{run.name}.png"
        fig.savefig(out, dpi=150)
        roi_sel = (centers >= run.roi_mv[0]) & (centers <= run.roi_mv[1])
        print(f"measured ROI rate: {meas_rate_density[roi_sel].sum():.4f} c/s, "
              f"simulated: {sim_rate[roi_sel].sum():.4f} c/s")
        print(f"plot: {out}")
    elif args.command == "field-run":
        from .field import run_field

        run_dir = run_field(
            args.components, args.detector, args.run_dir,
            threads=args.threads, live_time_s=args.live_time, seed=args.seed,
        )
        print(f"field run complete: {run_dir}")
    elif args.command == "field-compare":
        from .config import load_yaml
        from .daqmodel import DaqSettings
        from .field import field_compare
        from .matrix import ResponseMatrix
        from .pulse import PulseTemplate

        matrices = {}
        for spec in args.matrix:
            kind, _, path = spec.partition("=")
            matrices[kind] = ResponseMatrix.load(path)
        if args.resolution:
            matrices = {k: rm.with_resolution(*args.resolution)
                        for k, rm in matrices.items()}
        daq = DaqSettings.from_yaml(load_yaml(args.daq))
        pulse_cfg = load_yaml(args.pulse)
        template = PulseTemplate.from_yaml(pulse_cfg, daq.sample_interval_ns)
        report = field_compare(
            args.field_run_dir, matrices, daq, template,
            ac_tau_us=pulse_cfg.get("ac_coupling_tau_us", 0.0),
            seed=args.seed, out_npz=args.out,
        )
        print(json.dumps(report, indent=2))
    elif args.command == "pulse-train":
        import numpy as np

        from .components import build_components
        from .config import load_yaml
        from .daqmodel import DaqSettings
        from .matrix import ResponseMatrix
        from .pulse import PulseTemplate
        from .pulsetrain import simulate

        matrices = {}
        for spec in args.matrix:
            kind, _, path = spec.partition("=")
            matrices[kind] = ResponseMatrix.load(path)
        if args.resolution:
            matrices = {k: rm.with_resolution(*args.resolution)
                        for k, rm in matrices.items()}
        comp_cfg = load_yaml(args.components)
        daq = DaqSettings.from_yaml(load_yaml(args.daq))
        pulse_cfg = load_yaml(args.pulse)
        template = PulseTemplate.from_yaml(pulse_cfg, daq.sample_interval_ns)
        comps, info = build_components(comp_cfg, matrices)
        duration = args.duration or comp_cfg.get("live_time_s", 60.0)
        res = simulate(
            comps, daq, template, duration,
            ac_tau_us=pulse_cfg.get("ac_coupling_tau_us", 0.0),
            rng=np.random.default_rng(args.seed or None),
        )
        print(f"components: {json.dumps(info, indent=1)}")
        print(f"arrivals: {res.arrivals}, triggers: {len(res.triggers)}, "
              f"pile-up fraction: {res.pileup_fraction:.4f}, "
              f"dead-time fraction: {res.deadtime_fraction:.4f}")
        if args.out:
            edges_mv = np.arange(0.0, 1601.0, 1.0)
            np.savez_compressed(
                args.out,
                edges_mv=edges_mv,
                spectrum_all=res.spectrum(edges_mv, "all"),
                spectrum_clean=res.spectrum(edges_mv, "clean"),
                spectrum_pileup=res.spectrum(edges_mv, "pileup"),
                single_event_heights_mv=res.single_event_heights_mv,
                triggers=res.triggers,
                info=json.dumps({"components": info,
                                 "duration_s": res.duration_s,
                                 **res.extras}),
            )
            print(f"written: {args.out}")
    elif args.command == "unfold":
        from pathlib import Path

        from .matrix import ResponseMatrix
        from .unfold import unfold_channel, write_outputs

        matrices = {}
        for spec in args.matrix:
            kind, _, path = spec.partition("=")
            matrices[kind] = ResponseMatrix.load(path)
        if not matrices:
            parser.error("give at least one --matrix KIND=NPZ")
        inc_rebin = {"neutron": 4, "gamma": 4}
        for spec in args.inc_rebin:
            kind, _, k = spec.partition("=")
            inc_rebin[kind] = int(k)
        root = Path(args.out_dir or f"results/unfold/{Path(args.h5).stem}")
        for ch in args.channel:
            res = unfold_channel(
                args.h5, ch, matrices,
                search_mv=tuple(args.search_mv) if args.search_mv else None,
                inc_rebin=inc_rebin, dep_max_mev=args.dep_max_mev,
                fit_lo_mv=args.fit_lo_mv, rebin_factor=args.rebin,
                max_iter=args.max_iter, n_boot=args.bootstrap,
            )
            summary = write_outputs(res, root / f"channel_{ch}")
            states = ", ".join(
                f"{s['gain_mv_per_mev']:.1f} mV/MeV (w {s['weight']:.2f})"
                for s in summary["states"])
            print(f"channel {ch}: states [{states}]  "
                  f"chi2/ndof {summary['mlem']['chi2_ndof']:.2f} "
                  f"({summary['mlem']['iterations']} iterations)")
            for kind, k in summary["kinds"].items():
                print(f"  {kind}: {k['flux_mean_cm2_s']:.4e} "
                      f"+- {k['flux_mean_err_cm2_s']:.1e} cm^-2 s^-1 mean flux")
            print(f"  outputs: {root / f'channel_{ch}'}")
    elif args.command == "validate":
        from .validate import run_validation

        report = run_validation(
            args.detector, out_dir=args.out_dir, threads=args.threads,
            quick=args.quick,
        )
        for name, chk in report["checks"].items():
            print(f"{name}: {chk['status']}")
        print(f"overall: {'pass' if report['passed'] else 'FAIL'}")
        return 0 if report["passed"] else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
