"""Offline Ansys Fluent CFF (.dat.h5) Euler-Lagrange droplet-gas conservation & parcel auditor."""
from __future__ import annotations

from pathlib import Path
from typing import Any
import h5py
import numpy as np


def _find_particle_group(h5: h5py.File) -> tuple[str | None, h5py.Group | None]:
    candidates = [
        "results/1/phase-1/particles",
        "results/1/mixture/particles",
    ]
    for path in candidates:
        if path in h5 and isinstance(h5[path], h5py.Group):
            return path, h5[path]
    # Fallback search
    found: list[tuple[str, h5py.Group]] = []

    def _visit(name: str, obj: Any) -> None:
        if isinstance(obj, h5py.Group) and name.endswith("/particles"):
            found.append((name, obj))

    h5.visititems(_visit)
    return found[0] if found else (None, None)


def _find_cell_dataset(h5: h5py.File, var_name: str) -> np.ndarray | None:
    """Locate a Fluent CFF cell variable (e.g., SV_DPMS_CONCENTRATION, SV_DPMS_ENERGY) and concatenate zones."""
    arrays: list[np.ndarray] = []

    def _visit(name: str, obj: Any) -> None:
        parts = name.split("/")
        if isinstance(obj, h5py.Dataset) and var_name in parts:
            arrays.append(np.asarray(obj[()], dtype=np.float64).ravel())

    h5.visititems(_visit)
    if not arrays:
        return None
    return np.concatenate(arrays)


def _extract_flow_time(h5: h5py.File) -> float | None:
    for path in ("settings/Common/rpvars", "results/1/flow-time"):
        if path in h5 and isinstance(h5[path], h5py.Dataset):
            val = h5[path][()]
            if np.isscalar(val):
                return float(val)
    # Check attributes on results/1
    if "results/1" in h5:
        for key in ("flow-time", "flow_time", "time"):
            if key in h5["results/1"].attrs:
                return float(h5["results/1"].attrs[key])
    return None


def audit_fluent_h5(
    dat_h5_path: Path,
    *,
    droplet_density_kg_m3: float = 997.0,
    expected_injection_rate_kg_s: float | None = None,
    captured_mass_kg: float = 0.0,
    escaped_mass_kg: float = 0.0,
    flow_time_s: float | None = None,
    dilute_alpha_limit: float = 0.10,
    export_cloud_npz: Path | None = None,
) -> dict[str, Any]:
    """Audit a Fluent CFF .dat.h5 file offline with zero Fluent license consumption."""
    src = Path(dat_h5_path).resolve()
    if not src.is_file():
        raise FileNotFoundError(f"Fluent CFF data file not found: {src}")

    warnings: list[str] = []
    anomalies: list[str] = []

    with h5py.File(src, "r") as h5:
        detected_time = _extract_flow_time(h5)
        t_s = flow_time_s if flow_time_s is not None else detected_time

        p_path, p_group = _find_particle_group(h5)
        total_parcels = 0
        total_active_mass = 0.0
        all_finite = True
        stored_bytes = 0
        logical_bytes = 0
        per_injection: list[dict[str, Any]] = []

        diameters: list[np.ndarray] = []
        weights: list[np.ndarray] = []
        temps: list[np.ndarray] = []
        cloud_fields: dict[str, list[np.ndarray]] = {
            k: []
            for k in (
                "position_x",
                "position_y",
                "position_z",
                "velocity_x",
                "velocity_y",
                "velocity_z",
                "temperature",
                "diameter",
                "mass",
                "number_in_parcel",
            )
        }

        if p_group is not None:
            for inj_name, grp in p_group.items():
                if not isinstance(grp, h5py.Group) or "mass" not in grp:
                    continue
                m_single = np.asarray(grp["mass"][()], dtype=np.float64).ravel()
                n_parcel = (
                    np.asarray(grp["number_in_parcel"][()], dtype=np.float64).ravel()
                    if "number_in_parcel" in grp
                    else np.ones_like(m_single)
                )
                parcel_masses = m_single * n_parcel
                inj_mass = float(parcel_masses.sum())
                inj_count = int(m_single.size)
                total_parcels += inj_count
                total_active_mass += inj_mass

                inj_info: dict[str, Any] = {
                    "injection": inj_name,
                    "parcels": inj_count,
                    "active_mass_kg": inj_mass,
                }
                if "diameter" in grp:
                    d_arr = np.asarray(grp["diameter"][()], dtype=np.float64).ravel()
                    diameters.append(d_arr)
                    weights.append(n_parcel)
                    d32 = float(np.sum(n_parcel * d_arr**3) / max(np.sum(n_parcel * d_arr**2), 1e-30))
                    inj_info["sauter_d32_um"] = round(d32 * 1e6, 3)
                if "temperature" in grp:
                    t_arr = np.asarray(grp["temperature"][()], dtype=np.float64).ravel()
                    temps.append(t_arr)
                    inj_info["temp_min_K"] = round(float(t_arr.min()), 3)
                    inj_info["temp_max_K"] = round(float(t_arr.max()), 3)
                    inj_info["temp_mass_mean_K"] = round(
                        float(np.sum(parcel_masses * t_arr) / max(inj_mass, 1e-30)), 3
                    )

                for key, bucket in cloud_fields.items():
                    if key in grp:
                        bucket.append(np.asarray(grp[key][()], dtype=np.float64).ravel())

                for ds in grp.values():
                    if isinstance(ds, h5py.Dataset):
                        arr = ds[()]
                        if np.issubdtype(arr.dtype, np.number):
                            all_finite = all_finite and bool(np.isfinite(arr).all())
                        stored_bytes += int(ds.id.get_storage_size())
                        logical_bytes += int(ds.size * ds.dtype.itemsize)

                per_injection.append(inj_info)

        # Global droplet size & temperature statistics
        d10_um = None
        d32_um = None
        if diameters:
            d_all = np.concatenate(diameters)
            w_all = np.concatenate(weights)
            w_sum = max(float(w_all.sum()), 1e-30)
            d10_um = round(float(np.sum(w_all * d_all) / w_sum) * 1e6, 3)
            d32_um = round(float(np.sum(w_all * d_all**3) / max(float(np.sum(w_all * d_all**2)), 1e-30)) * 1e6, 3)

        droplet_temp_stats = None
        if temps:
            t_all = np.concatenate(temps)
            droplet_temp_stats = {
                "min_K": round(float(t_all.min()), 3),
                "mean_K": round(float(t_all.mean()), 3),
                "max_K": round(float(t_all.max()), 3),
            }

        # Gas-phase DPM coupling fields
        conc = _find_cell_dataset(h5, "SV_DPMS_CONCENTRATION")
        dpm_energy = _find_cell_dataset(h5, "SV_DPMS_ENERGY")
        dpm_xmom = _find_cell_dataset(h5, "SV_DPMS_XMOM")
        gas_temp = _find_cell_dataset(h5, "SV_T")

        max_conc = float(np.max(conc)) if conc is not None and conc.size else None
        max_alpha_d = (
            float(max_conc / droplet_density_kg_m3)
            if max_conc is not None and droplet_density_kg_m3 > 0
            else None
        )
        if max_alpha_d is not None and max_alpha_d > dilute_alpha_limit:
            warnings.append(
                f"Max local droplet volume fraction alpha_d={max_alpha_d:.4f} exceeds dilute-DPM threshold "
                f"({dilute_alpha_limit:.2f}); consider volume displacement / dense-DPM / Eulerian-Eulerian modeling."
            )

        energy_l1 = float(np.sum(np.abs(dpm_energy))) if dpm_energy is not None and dpm_energy.size else None
        xmom_l1 = float(np.sum(np.abs(dpm_xmom))) if dpm_xmom is not None and dpm_xmom.size else None
        if total_parcels > 0 and energy_l1 is not None and energy_l1 == 0.0:
            if (xmom_l1 is not None and xmom_l1 > 0.0) or (
                droplet_temp_stats and gas_temp is not None and gas_temp.size
                and abs(float(gas_temp.mean()) - droplet_temp_stats["mean_K"]) > 1.0
            ):
                anomalies.append(
                    "SILENT_ZERO_THERMAL_COUPLING: Active parcels exist with non-zero momentum/temperature gap, "
                    "but SV_DPMS_ENERGY is identically zero! Check DEFINE_DPM_PROPERTY for missing tp->enthalpy assignment (rule DPM001)."
                )

        if not all_finite:
            anomalies.append("NON_FINITE_PARTICLE_DATA: NaN or Inf values detected in particle datasets.")

        # Mass inventory closure
        inventory = None
        if expected_injection_rate_kg_s is not None and t_s is not None and t_s > 0:
            expected_mass = expected_injection_rate_kg_s * t_s
            accounted = total_active_mass + captured_mass_kg + escaped_mass_kg
            residual = accounted - expected_mass
            rel_residual = residual / expected_mass if expected_mass > 0 else 0.0
            inventory = {
                "flow_time_s": t_s,
                "expected_injected_mass_kg": expected_mass,
                "active_mass_kg": total_active_mass,
                "captured_mass_kg": captured_mass_kg,
                "escaped_mass_kg": escaped_mass_kg,
                "residual_kg": residual,
                "relative_residual": rel_residual,
                "closure_pass_1pct": abs(rel_residual) <= 0.01,
            }
            if abs(rel_residual) > 0.01:
                warnings.append(
                    f"Droplet mass inventory closure residual is {rel_residual * 100:.2f}% (>1%); "
                    "check unrecorded trapped/escaped/incomplete trajectories."
                )

        if export_cloud_npz is not None:
            packed = {k: np.concatenate(v) for k, v in cloud_fields.items() if v}
            out_npz = Path(export_cloud_npz).resolve()
            out_npz.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(out_npz, **packed)

    return {
        "file": str(src),
        "native_file_bytes": src.stat().st_size,
        "flow_time_s": t_s,
        "particle_group_path": p_path,
        "active_parcels": total_parcels,
        "active_mass_kg": total_active_mass,
        "sauter_d32_um": d32_um,
        "arithmetic_d10_um": d10_um,
        "droplet_temperature": droplet_temp_stats,
        "all_particle_fields_finite": all_finite,
        "particle_storage_bytes": stored_bytes,
        "particle_logical_bytes": logical_bytes,
        "coupling_fields": {
            "max_dpm_concentration_kg_m3": max_conc,
            "max_droplet_volume_fraction": round(max_alpha_d, 6) if max_alpha_d is not None else None,
            "dilute_regime_ok": (max_alpha_d <= dilute_alpha_limit) if max_alpha_d is not None else None,
            "sv_dpms_energy_l1_sum": energy_l1,
            "sv_dpms_xmom_l1_sum": xmom_l1,
        },
        "inventory_closure": inventory,
        "per_injection": per_injection,
        "anomalies": anomalies,
        "warnings": warnings,
        "status": "FAIL" if anomalies else ("WARN" if warnings else "PASS"),
    }
