"""Unified CLI for fluent-dpm-kit."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

from . import __version__
from .conservation_gate import ConservationPolicy, evaluate_monitor_csv, parse_fluent_transcript
from .diagnostics_plot import render_diagnostic_dashboard
from .h5_audit import audit_fluent_h5
from .mesh_builder import write_2d_channel_msh, write_3d_box_msh
from .udf_lint import lint_udf_file


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="fluent-dpm",
        description="Ansys Fluent Euler-Lagrange (Droplet-Gas Two-Phase) CFD Toolkit: UDF linter, offline CFF HDF5 auditor, step-gated conservation checks, and parametric benchmark meshes.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="cmd", required=True)

    # lint-udf
    p_lint = sub.add_parser("lint-udf", help="Static-audit Fluent C UDFs for two-phase DPM, MPI, and Linux udf_names.c traps")
    p_lint.add_argument("files", nargs="+", type=Path, help="One or more .c UDF files")

    # audit-h5
    p_h5 = sub.add_parser("audit-h5", help="Audit Fluent CFF .dat.h5 droplet parcels, D32, coupling & mass closure offline")
    p_h5.add_argument("dat_h5", type=Path, help="Path to Fluent .dat.h5 file")
    p_h5.add_argument("--rho-d", type=float, default=997.0, help="Droplet liquid density in kg/m^3 (default: 997)")
    p_h5.add_argument("--mdot", type=float, default=None, help="Expected total spray injection mass rate in kg/s")
    p_h5.add_argument("--captured", type=float, default=0.0, help="Captured liquid mass in kg")
    p_h5.add_argument("--escaped", type=float, default=0.0, help="Escaped liquid mass in kg")
    p_h5.add_argument("--time", type=float, default=None, help="Override physical flow time in s")
    p_h5.add_argument("--export-npz", type=Path, default=None, help="Export particle cloud arrays to .npz")

    # check-transcript
    p_trn = sub.add_parser("check-transcript", help="Parse Fluent .trn / solver.log with strict per-step convergence detection")
    p_trn.add_argument("transcript", type=Path, help="Path to Fluent transcript or log")

    # gate
    p_gate = sub.add_parser("gate", help="Run per-step & stage-integrated two-phase conservation gate on a monitor CSV")
    p_gate.add_argument("monitor_csv", type=Path, help="Path to transient monitor CSV")
    p_gate.add_argument("--dt", type=float, default=0.01, help="Physical time step size in s (default: 0.01)")
    p_gate.add_argument("--target-time", type=float, default=None, help="Expected terminal flow time in s")
    p_gate.add_argument("--plot", type=Path, default=None, help="Optional output PNG path for 4-panel diagnostic dashboard")

    # make-mesh
    p_mesh = sub.add_parser("make-mesh", help="Generate a parametric Fluent ASCII (.msh) benchmark mesh with zero CAD dependency")
    p_mesh.add_argument("kind", choices=["2d-channel", "3d-box"], help="Benchmark mesh topology")
    p_mesh.add_argument("output", type=Path, help="Output .msh file path")
    p_mesh.add_argument("--nx", type=int, default=None)
    p_mesh.add_argument("--ny", type=int, default=None)
    p_mesh.add_argument("--nz", type=int, default=None)

    args = parser.parse_args(argv)

    if args.cmd == "lint-udf":
        reports = [lint_udf_file(p) for p in args.files]
        print(json.dumps(reports if len(reports) > 1 else reports[0], indent=2, ensure_ascii=False))
        if any(r["errors"] > 0 for r in reports):
            sys.exit(1)
        return

    if args.cmd == "audit-h5":
        res = audit_fluent_h5(
            args.dat_h5,
            droplet_density_kg_m3=args.rho_d,
            expected_injection_rate_kg_s=args.mdot,
            captured_mass_kg=args.captured,
            escaped_mass_kg=args.escaped,
            flow_time_s=args.time,
            export_cloud_npz=args.export_npz,
        )
        print(json.dumps(res, indent=2, ensure_ascii=False))
        if res["status"] == "FAIL":
            sys.exit(1)
        return

    if args.cmd == "check-transcript":
        res = parse_fluent_transcript(args.transcript.read_text(encoding="utf-8", errors="replace"))
        print(json.dumps(res, indent=2, ensure_ascii=False))
        if res["status"] != "PASS":
            sys.exit(1)
        return

    if args.cmd == "gate":
        policy = ConservationPolicy(dt_s=args.dt)
        if args.plot is not None:
            res = render_diagnostic_dashboard(args.monitor_csv, args.plot, policy=policy)
            print(json.dumps(res, indent=2, ensure_ascii=False))
            if res["verdict"]["status"] != "PASS":
                sys.exit(1)
        else:
            res = evaluate_monitor_csv(args.monitor_csv, policy=policy, expected_end_time_s=args.target_time)
            print(json.dumps(res, indent=2, ensure_ascii=False))
            if res["status"] != "PASS":
                sys.exit(1)
        return

    if args.cmd == "make-mesh":
        if args.kind == "2d-channel":
            res = write_2d_channel_msh(args.output, nx=args.nx or 40, ny=args.ny or 16)
        else:
            res = write_3d_box_msh(args.output, nx=args.nx or 8, ny=args.ny or 8, nz=args.nz or 12)
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return


if __name__ == "__main__":
    main()
