"""Offline end-to-end showcase for fluent-dpm-kit (no Ansys Fluent license required)."""
from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
import tempfile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from fluent_dpm_kit.conservation_gate import ConservationPolicy, evaluate_monitor_csv
from fluent_dpm_kit.diagnostics_plot import render_diagnostic_dashboard
from fluent_dpm_kit.h5_audit import audit_fluent_h5
from fluent_dpm_kit.udf_lint import lint_udf_file


def build_demo_monitor_csv(dest: Path, n_steps: int = 100, dt: float = 0.01) -> None:
    """Generate a realistic converged 1.0 s transient spray cooling monitor ledger."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    mdot = 0.025  # 25 g/s canonical spray benchmark
    fieldnames = [
        "time_s",
        "residual_continuity",
        "residual_x_velocity",
        "residual_y_velocity",
        "residual_z_velocity",
        "residual_energy",
        "particle_clock_max_error_s",
        "gas_mass_relative_drift",
        "volume_mismatch_m3",
        "T_mass_K",
        "p_abs_Pa",
        "injected_mass_kg",
        "active_droplet_mass_kg",
        "captured_mass_kg",
        "droplet_mass_error_kg",
        "q_droplet_inventory_W",
        "dpm_energy_mismatch_W",
        "gas_energy_relative",
        "gas_energy_error_J",
    ]
    rng = np.random.default_rng(42)
    with dest.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for step in range(1, n_steps + 1):
            t = round(step * dt, 6)
            inj = mdot * t
            # Suspended mass ramps then saturates near residence time ~0.35 s
            active = mdot * 0.35 * (1.0 - np.exp(-t / 0.35))
            captured = max(0.0, inj - active)
            # Tiny numerical inventory residual (~0.08%)
            mass_err = inj * 0.0008 * np.sin(step * 0.15)
            q_drop = 1850.0 * (1.0 - np.exp(-t / 0.22)) + 30.0 * np.sin(step * 0.18)
            q_gap = 0.004 * q_drop * np.cos(step * 0.25)
            gas_drift = 1.8e-5 * (1.0 - np.exp(-t / 0.4)) + rng.normal(0.0, 2.5e-6)
            gas_e_rel = 0.0014 * (1.0 - np.exp(-t / 0.35)) + rng.normal(0.0, 1.5e-4)

            w.writerow({
                "time_s": f"{t:.6f}",
                "residual_continuity": f"{2.8e-4 * np.exp(-0.25 * t) + 1.1e-4 + abs(rng.normal(0, 1.8e-5)):.4e}",
                "residual_x_velocity": f"{7.5e-5 + abs(rng.normal(0, 9e-6)):.4e}",
                "residual_y_velocity": f"{6.8e-5 + abs(rng.normal(0, 8e-6)):.4e}",
                "residual_z_velocity": f"{8.2e-5 + abs(rng.normal(0, 9e-6)):.4e}",
                "residual_energy": f"{3.2e-7 + abs(rng.normal(0, 4e-8)):.4e}",
                "particle_clock_max_error_s": "0.0",
                "gas_mass_relative_drift": f"{gas_drift:.6e}",
                "volume_mismatch_m3": "1.2e-9",
                "T_mass_K": f"{345.0 - 8.4 * (1.0 - np.exp(-t / 0.65)):.4f}",
                "p_abs_Pa": f"{2.0e5 + 3.4e3 * t:.2f}",
                "injected_mass_kg": f"{inj:.8f}",
                "active_droplet_mass_kg": f"{active:.8f}",
                "captured_mass_kg": f"{captured + mass_err:.8f}",
                "droplet_mass_error_kg": f"{mass_err:.8e}",
                "q_droplet_inventory_W": f"{q_drop:.3f}",
                "dpm_energy_mismatch_W": f"{q_gap:.4f}",
                "gas_energy_relative": f"{gas_e_rel:.6e}",
                "gas_energy_error_J": f"{gas_e_rel * 1500.0:.4f}",
            })


def main() -> None:
    # 1. Lint all shipped C UDF templates (must all be PASS!)
    for c_file in sorted((ROOT / "templates" / "udf").glob("*.c")):
        res = lint_udf_file(c_file)
        print(f"UDF LINT {c_file.name}: {res['status']} (errors={res['errors']}, warnings={res['warnings']})")
        assert res["status"] == "PASS", res

    # 2. Generate canonical monitor ledger + publication-grade 4-panel dashboard PNG
    assets = ROOT / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="fluent-dpm-demo-") as td:
        csv_path = Path(td) / "demo_monitor.csv"
        build_demo_monitor_csv(csv_path)
        out = render_diagnostic_dashboard(
            csv_path,
            assets / "diagnostic-dashboard.png",
            policy=ConservationPolicy(dt_s=0.01),
            title="Fluent Two-Phase Droplet-Gas Conservation & Convergence Gate",
        )
        print("DASHBOARD:", out["dashboard_png"], "VERDICT:", out["verdict"]["status"])


if __name__ == "__main__":
    main()
