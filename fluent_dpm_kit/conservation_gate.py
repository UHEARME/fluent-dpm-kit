"""Step-gated convergence & two-phase conservation verification for Ansys Fluent transient DPM runs."""
from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import math
from pathlib import Path
import re
from typing import Any


@dataclass(frozen=True)
class ConservationPolicy:
    """Configurable per-step and stage-integrated conservation tolerances."""

    dt_s: float = 0.01
    continuity_limit: float = 1e-3
    velocity_limit: float = 1e-3
    energy_limit: float = 1e-6
    max_particle_clock_lag_s: float = 0.010001
    max_gas_mass_relative_drift: float = 1e-4
    max_volume_mismatch_m3: float = 1e-7
    min_temperature_K: float = 200.0
    max_temperature_K: float = 2500.0
    min_pressure_Pa: float = 1e3
    max_pressure_Pa: float = 5e7
    dpm_step_energy_fraction: float = 0.05
    dpm_step_energy_floor_W: float = 100.0
    dpm_stage_energy_fraction: float = 0.01
    dpm_stage_energy_floor_J: float = 1.0
    droplet_mass_closure_fraction: float = 0.005
    gas_energy_step_fraction: float = 0.05
    gas_energy_step_floor_J: float = 1.0
    gas_energy_stage_fraction: float = 0.005


FATAL_LOG_PATTERNS = re.compile(
    r"(^|\n)\s*(Error:|Error Object:|[\w.]+\(\d+.*error:|lld-link:\s*error:)"
    r"|floating point exception|Divergence detected|capture ledger (?:full|allocation failed)"
    r"|not found -- will not use it|MPI Application rank \d+ exited",
    re.IGNORECASE,
)

FLOW_TIME_RE = re.compile(r"Flow time\s*=\s*([0-9.eE+-]+)s?,\s*time step\s*=\s*(\d+)", re.IGNORECASE)
RESIDUAL_ROW_RE = re.compile(
    r"^\s*(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)"
)
CONVERGED_RE = re.compile(r"solution is converged", re.IGNORECASE)


def parse_fluent_transcript(text: str) -> dict[str, Any]:
    """Parse Fluent transient transcript strictly per physical step.

    Avoids the common bug of counting raw occurrences of 'solution is converged' across the
    entire log (Fluent often echoes the previous step's convergence banner at the start of the
    next step's iteration table).
    """
    steps: list[dict[str, Any]] = []
    fatal_matches: list[str] = []

    for m in FATAL_LOG_PATTERNS.finditer(text):
        snippet = m.group(0).strip().splitlines()[0][:120]
        if snippet not in fatal_matches:
            fatal_matches.append(snippet)

    cur_step: dict[str, Any] | None = None
    saw_iter_since_step = False
    raw_converged_mentions = 0

    for line in text.splitlines():
        if CONVERGED_RE.search(line):
            raw_converged_mentions += 1

        ft = FLOW_TIME_RE.search(line)
        if ft:
            if cur_step is not None:
                steps.append(cur_step)
            cur_step = {
                "time_step": int(ft.group(2)),
                "flow_time_s": float(ft.group(1)),
                "iterations": 0,
                "last_iter": None,
                "converged": False,
                "residuals": None,
            }
            saw_iter_since_step = False
            continue

        if cur_step is None:
            continue

        rm = RESIDUAL_ROW_RE.match(line)
        if rm:
            saw_iter_since_step = True
            cur_step["iterations"] += 1
            cur_step["last_iter"] = int(rm.group(1))
            cur_step["residuals"] = {
                "continuity": float(rm.group(2)),
                "x_velocity": float(rm.group(3)),
                "y_velocity": float(rm.group(4)),
                "z_velocity": float(rm.group(5)),
                "energy": float(rm.group(6)),
            }
            continue

        # Only count convergence AFTER at least one fresh residual row in THIS physical step
        if saw_iter_since_step and CONVERGED_RE.search(line):
            cur_step["converged"] = True

    if cur_step is not None:
        steps.append(cur_step)

    converged_steps = sum(1 for s in steps if s["converged"])
    unconverged_steps = [s["time_step"] for s in steps if not s["converged"]]
    last_converged_time = max((s["flow_time_s"] for s in steps if s["converged"]), default=None)

    return {
        "total_steps": len(steps),
        "converged_steps": converged_steps,
        "unconverged_step_numbers": unconverged_steps,
        "raw_converged_banner_count": raw_converged_mentions,
        "false_banner_inflation": max(0, raw_converged_mentions - converged_steps),
        "last_flow_time_s": steps[-1]["flow_time_s"] if steps else None,
        "last_converged_time_s": last_converged_time,
        "fatal_errors": fatal_matches,
        "status": "FAIL" if (fatal_matches or unconverged_steps or not steps) else "PASS",
        "steps": steps,
    }


def evaluate_step(row: dict[str, float], policy: ConservationPolicy = ConservationPolicy()) -> list[str]:
    """Validate a single physical time step row against all numerical & two-phase conservation gates."""
    if not all(math.isfinite(v) for v in row.values()):
        return ["Non-finite (NaN/Inf) value encountered in step telemetry"]

    errors: list[str] = []

    if row.get("particle_clock_max_error_s", 0.0) > policy.max_particle_clock_lag_s:
        errors.append("Particle integration clock lags behind fluid flow time")

    for eq, tol in (
        ("continuity", policy.continuity_limit),
        ("x_velocity", policy.velocity_limit),
        ("y_velocity", policy.velocity_limit),
        ("z_velocity", policy.velocity_limit),
        ("energy", policy.energy_limit),
    ):
        key = f"residual_{eq}"
        if key in row and row[key] > tol:
            errors.append(f"Residual {eq} ({row[key]:.2e}) exceeds tolerance ({tol:.2e})")

    if "gas_mass_relative_drift" in row and abs(row["gas_mass_relative_drift"]) > policy.max_gas_mass_relative_drift:
        errors.append(f"Gas mass relative drift {row['gas_mass_relative_drift']:.2e} exceeds {policy.max_gas_mass_relative_drift:.2e}")

    if "volume_mismatch_m3" in row and abs(row["volume_mismatch_m3"]) > policy.max_volume_mismatch_m3:
        errors.append(f"Geometric volume mismatch {row['volume_mismatch_m3']:.2e} m^3")

    if "T_mass_K" in row and not (policy.min_temperature_K < row["T_mass_K"] < policy.max_temperature_K):
        errors.append(f"Mass-averaged gas temperature out of physical bounds: {row['T_mass_K']} K")

    if "p_abs_Pa" in row and not (policy.min_pressure_Pa < row["p_abs_Pa"] < policy.max_pressure_Pa):
        errors.append(f"Absolute pressure out of physical bounds: {row['p_abs_Pa']} Pa")

    # Per-step two-way DPM energy exchange parity (gas SV_DPMS_ENERGY integral vs droplet enthalpy delta)
    if "dpm_energy_mismatch_W" in row and "q_droplet_inventory_W" in row:
        allowed = max(policy.dpm_step_energy_floor_W, policy.dpm_step_energy_fraction * abs(row["q_droplet_inventory_W"]))
        if abs(row["dpm_energy_mismatch_W"]) > allowed:
            errors.append(
                f"Two-way DPM energy mismatch {row['dpm_energy_mismatch_W']:.2f} W exceeds {allowed:.2f} W "
                "(check phase-occupancy history commit or DEFINE_DPM_PROPERTY enthalpy)"
            )

    if "gas_energy_relative" in row and "gas_energy_error_J" in row:
        if (
            abs(row["gas_energy_relative"]) > policy.gas_energy_step_fraction
            and abs(row["gas_energy_error_J"]) > policy.gas_energy_step_floor_J
        ):
            errors.append(
                f"Gas total energy residual {row['gas_energy_error_J']:.2f} J ({row['gas_energy_relative'] * 100:.2f}%)"
            )

    return errors


def evaluate_monitor_csv(
    csv_path: Path,
    policy: ConservationPolicy = ConservationPolicy(),
    *,
    expected_end_time_s: float | None = None,
) -> dict[str, Any]:
    """Run full per-step AND stage-integrated conservation audit on a monitor CSV ledger."""
    src = Path(csv_path).resolve()
    with src.open(encoding="utf-8-sig", newline="") as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]

    if not rows:
        return {"file": str(src), "status": "FAIL", "steps": 0, "errors": ["Empty monitor CSV"]}

    errors: list[str] = []
    failed_steps: list[dict[str, Any]] = []

    for idx, row in enumerate(rows, 1):
        step_errs = evaluate_step(row, policy)
        if step_errs:
            failed_steps.append({"step": idx, "time_s": row.get("time_s"), "errors": step_errs})
        if idx > 1 and "time_s" in row and "time_s" in rows[idx - 2]:
            dt_obs = row["time_s"] - rows[idx - 2]["time_s"]
            if dt_obs <= 0 or abs(dt_obs - policy.dt_s) > max(1e-7, policy.dt_s * 1e-3):
                errors.append(f"Step {idx}: non-uniform or duplicate physical time step dt={dt_obs:.6g} s")

    if failed_steps:
        errors.append(f"{len(failed_steps)}/{len(rows)} step(s) failed per-step conservation or residual gates")

    last = rows[-1]
    if expected_end_time_s is not None and "time_s" in last:
        if abs(last["time_s"] - expected_end_time_s) > 1e-7:
            errors.append(f"Terminal time {last['time_s']} s != expected {expected_end_time_s} s")

    # Stage-integrated droplet mass closure
    droplet_closure_rel = None
    if "droplet_mass_error_kg" in last and "injected_mass_kg" in last and last["injected_mass_kg"] > 0:
        droplet_closure_rel = abs(last["droplet_mass_error_kg"]) / last["injected_mass_kg"]
        if droplet_closure_rel > policy.droplet_mass_closure_fraction:
            errors.append(
                f"Cumulative droplet mass closure error {droplet_closure_rel * 100:.3f}% "
                f"> {policy.droplet_mass_closure_fraction * 100:.2f}%"
            )

    # Stage-integrated two-way DPM energy parity
    dpm_integrated_ratio = None
    if "dpm_energy_mismatch_W" in rows[0] and "q_droplet_inventory_W" in rows[0]:
        mismatch_J = sum(abs(r["dpm_energy_mismatch_W"]) * policy.dt_s for r in rows)
        scale_J = sum(abs(r["q_droplet_inventory_W"]) * policy.dt_s for r in rows)
        dpm_integrated_ratio = mismatch_J / max(scale_J, 1e-12)
        if mismatch_J > max(policy.dpm_stage_energy_fraction * scale_J, policy.dpm_stage_energy_floor_J):
            errors.append(f"Stage-integrated DPM energy mismatch {mismatch_J:.2f} J ({dpm_integrated_ratio * 100:.2f}%)")

    # Terminal gas energy closure
    if "gas_energy_relative" in last and abs(last["gas_energy_relative"]) > policy.gas_energy_stage_fraction:
        errors.append(
            f"Terminal gas total energy closure error {last['gas_energy_relative'] * 100:.2f}% "
            f"> {policy.gas_energy_stage_fraction * 100:.2f}%"
        )

    return {
        "file": str(src),
        "status": "PASS" if not errors else "BLOCKED",
        "steps": len(rows),
        "terminal_time_s": last.get("time_s"),
        "droplet_mass_closure_relative": round(droplet_closure_rel, 6) if droplet_closure_rel is not None else None,
        "dpm_energy_integrated_mismatch_ratio": round(dpm_integrated_ratio, 6) if dpm_integrated_ratio is not None else None,
        "failed_step_count": len(failed_steps),
        "first_failed_steps": failed_steps[:5],
        "errors": errors,
        "policy": asdict(policy),
    }
