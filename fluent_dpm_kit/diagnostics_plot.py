"""Publication-grade 4-panel two-phase droplet-gas CFD conservation & convergence dashboard."""
from __future__ import annotations

import csv
from pathlib import Path
from typing import Any
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .conservation_gate import ConservationPolicy, evaluate_monitor_csv


def render_diagnostic_dashboard(
    monitor_csv: Path,
    output_png: Path,
    policy: ConservationPolicy = ConservationPolicy(),
    title: str = "Fluent Droplet-Gas Two-Phase Conservation & Convergence Gate",
) -> dict[str, Any]:
    """Render a clean 4-panel engineering audit PNG from a transient monitor CSV."""
    src = Path(monitor_csv).resolve()
    with src.open(encoding="utf-8-sig", newline="") as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    if not rows:
        raise ValueError(f"No rows in {src}")

    verdict = evaluate_monitor_csv(src, policy)
    t = np.array([r["time_s"] for r in rows])

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.9,
        "grid.color": "#e2e8f0",
        "grid.linestyle": "--",
        "grid.linewidth": 0.7,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2), dpi=180)
    fig.patch.set_facecolor("#f8fafc")

    # Header banner
    badge_color = "#15803d" if verdict["status"] == "PASS" else "#b91c1c"
    fig.suptitle(title, fontsize=13.2, fontweight="bold", color="#0f172a", y=0.962, x=0.03, ha="left")
    fig.text(
        0.97,
        0.962,
        f" VERDICT: {verdict['status']} · {verdict['steps']} steps · t={t[-1]:.2f}s ",
        fontsize=10.0,
        fontweight="bold",
        color="white",
        ha="right",
        va="center",
        bbox=dict(boxstyle="round,pad=0.38", facecolor=badge_color, edgecolor="none"),
    )

    # Panel A: Per-Step Scaled Residuals
    ax = axes[0, 0]
    ax.set_facecolor("white")
    ax.semilogy(t, [r["residual_continuity"] for r in rows], label="Continuity", color="#1d4ed8", lw=2.0)
    ax.semilogy(t, [r["residual_x_velocity"] for r in rows], label="Velocity (max)", color="#0891b2", lw=1.6)
    ax.semilogy(t, [r["residual_energy"] for r in rows], label="Energy", color="#d97706", lw=2.0)
    ax.axhline(policy.continuity_limit, color="#1d4ed8", ls=":", lw=1.1, alpha=0.8, label=f"Cont. gate ({policy.continuity_limit:.0e})")
    ax.axhline(policy.energy_limit, color="#d97706", ls=":", lw=1.1, alpha=0.8, label=f"Energy gate ({policy.energy_limit:.0e})")
    ax.set_title("(a) Per-Step Final Residuals (Anti-False-Convergence)", fontsize=10.5, fontweight="bold", color="#0f172a", loc="left")
    ax.set_xlabel("Physical Flow Time (s)", fontsize=9.5)
    ax.set_ylabel("Scaled Residual", fontsize=9.5)
    ax.grid(True, which="major")
    ax.legend(fontsize=8, ncol=2, frameon=True, facecolor="white", edgecolor="#e2e8f0")

    # Panel B: Lagrangian Droplet Mass Inventory Closure
    ax = axes[0, 1]
    ax.set_facecolor("white")
    inj = np.array([r.get("injected_mass_kg", 0.0) for r in rows]) * 1e3
    act = np.array([r.get("active_droplet_mass_kg", 0.0) for r in rows]) * 1e3
    cap = np.array([r.get("captured_mass_kg", 0.0) for r in rows]) * 1e3
    err = np.array([abs(r.get("droplet_mass_error_kg", 0.0)) for r in rows]) * 1e3
    ax.plot(t, inj, label="Cumulative Injected (g)", color="#0f172a", lw=2.2)
    ax.plot(t, act + cap, "--", label="Active + Captured (g)", color="#16a34a", lw=2.0)
    ax.fill_between(t, 0, act, color="#38bdf8", alpha=0.22, label="Suspended Droplets (g)")
    ax.fill_between(t, act, act + cap, color="#22c55e", alpha=0.18, label="Wall/Pool Captured (g)")
    ax2 = ax.twinx()
    ax2.plot(t, err, ":", color="#dc2626", lw=1.5, label="|Mass Residual| (g)")
    ax2.set_ylabel("|Inventory Residual| (g)", fontsize=9, color="#dc2626")
    ax2.tick_params(axis="y", colors="#dc2626", labelsize=8.5)
    ax.set_title("(b) Lagrangian Droplet Mass Inventory Closure", fontsize=10.5, fontweight="bold", color="#0f172a", loc="left")
    ax.set_xlabel("Physical Flow Time (s)", fontsize=9.5)
    ax.set_ylabel("Liquid Mass (g)", fontsize=9.5)
    ax.grid(True)
    b1, bl1 = ax.get_legend_handles_labels()
    b2, bl2 = ax2.get_legend_handles_labels()
    ax.legend(b1 + b2, bl1 + bl2, fontsize=7.8, loc="upper left", frameon=True, facecolor="white", edgecolor="#e2e8f0")

    # Panel C: Two-Way DPM Energy Exchange Parity (Gas Source vs Droplet Enthalpy)
    ax = axes[1, 0]
    ax.set_facecolor("white")
    q_drop = np.array([r.get("q_droplet_inventory_W", 0.0) for r in rows])
    q_gas = q_drop - np.array([r.get("dpm_energy_mismatch_W", 0.0) for r in rows])
    ax.plot(t, q_drop, label="Droplet Enthalpy Rate (W)", color="#7c3aed", lw=2.1)
    ax.plot(t, q_gas, "--", label="Gas SV_DPMS_ENERGY Integral (W)", color="#059669", lw=1.9)
    ax.fill_between(t, q_drop, q_gas, color="#ef4444", alpha=0.20, label="Two-Way Exchange Gap")
    ax.set_title("(c) Two-Way DPM Thermal Coupling Parity (DPM001 Guard)", fontsize=10.5, fontweight="bold", color="#0f172a", loc="left")
    ax.set_xlabel("Physical Flow Time (s)", fontsize=9.5)
    ax.set_ylabel("Heat Exchange Rate (W)", fontsize=9.5)
    ax.grid(True)
    ax.legend(fontsize=8.2, frameon=True, facecolor="white", edgecolor="#e2e8f0")

    # Panel D: Gas-Phase Mass Drift & Total Energy Closure
    ax = axes[1, 1]
    ax.set_facecolor("white")
    mass_ppm = np.array([r.get("gas_mass_relative_drift", 0.0) for r in rows]) * 1e6
    e_pct = np.array([r.get("gas_energy_relative", 0.0) for r in rows]) * 100.0
    ax.plot(t, mass_ppm, color="#2563eb", lw=2.0, label="Dry-Gas Mass Drift (ppm)")
    ax.axhline(policy.max_gas_mass_relative_drift * 1e6, color="#2563eb", ls=":", lw=1.1, alpha=0.8, label="Mass gate (+100 ppm)")
    ax.axhline(-policy.max_gas_mass_relative_drift * 1e6, color="#2563eb", ls=":", lw=1.1, alpha=0.8)
    ax.set_ylabel("Gas Mass Relative Drift (ppm)", fontsize=9.5, color="#2563eb")
    ax.tick_params(axis="y", colors="#2563eb", labelsize=8.5)
    ax.set_xlabel("Physical Flow Time (s)", fontsize=9.5)
    ax.grid(True)

    ax_r = ax.twinx()
    ax_r.plot(t, e_pct, color="#ea580c", lw=2.0, ls="-.", label="Gas Energy Residual (%)")
    ax_r.axhline(policy.gas_energy_stage_fraction * 100.0, color="#ea580c", ls=":", lw=1.1, alpha=0.75)
    ax_r.axhline(-policy.gas_energy_stage_fraction * 100.0, color="#ea580c", ls=":", lw=1.1, alpha=0.75)
    ax_r.set_ylabel("Gas Energy Closure Residual (%)", fontsize=9.5, color="#ea580c")
    ax_r.tick_params(axis="y", colors="#ea580c", labelsize=8.5)
    ax.set_title("(d) Gas-Phase Mass & Total Energy Closure", fontsize=10.5, fontweight="bold", color="#0f172a", loc="left")

    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax_r.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, fontsize=8, loc="upper left", frameon=True, facecolor="white", edgecolor="#e2e8f0")

    fig.tight_layout(rect=(0.01, 0.01, 0.99, 0.925))
    out = Path(output_png).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180, facecolor=fig.get_facecolor())
    plt.close(fig)

    return {"dashboard_png": str(out), "verdict": verdict}
