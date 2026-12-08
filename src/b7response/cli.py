"""b7response command-line interface."""

from __future__ import annotations

import argparse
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
    return 0


if __name__ == "__main__":
    sys.exit(main())
