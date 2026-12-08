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

    p = sub.add_parser("pulse-train", help="rates -> recorded spectrum via DAQ model")
    p.add_argument("--components", required=True)
    p.add_argument("--daq", required=True)
    p.add_argument("--pulse", default="config/pulse/template_analytic.yaml")
    p.add_argument("--matrix", action="append", default=[],
                   metavar="KIND=NPZ", help="neutron=..., gamma=..., xray=...")
    p.add_argument("--duration", type=float, help="override live_time_s")
    p.add_argument("--out", help="write spectra + pulse list npz here")
    p.add_argument("--seed", type=int, default=0)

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
