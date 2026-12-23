"""Cross-version PyFluent (25.1 / 26.1, 0.35–0.42+) compatibility helpers for droplet-gas CFD."""
from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any
import numpy as np


def ensure_ascii_workdir(path: Path) -> Path:
    """Guard against Fluent internal Python UnicodeDecodeError in non-ASCII Windows directories."""
    resolved = Path(path).resolve()
    if not str(resolved).isascii():
        raise ValueError(
            f"Fluent native working directory must be ASCII-only to avoid flapi UnicodeDecodeError: {resolved}"
        )
    resolved.mkdir(parents=True, exist_ok=True)
    return resolved


def load_utf8_json(path: Path) -> Any:
    """Explicit UTF-8 JSON loader (avoids Windows default GBK locale decode errors inside solver scripts)."""
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


class OnDemandBridge:
    """Auto-probing UDF execute-on-demand wrapper with mandatory fresh-receipt verification.

    Fluent 25.1 vs 26.1 / PyFluent 0.35 vs 0.42 differ in whether `execute_on_demand` expects a
    Scheme string eval (`(%udf-on-demand "fn::lib")`) or a quoted TUI argument. Bare unquoted
    `fn::lib` is silently misparsed as a Scheme symbol in some builds.
    """

    def __init__(self, session: Any, library: str, workdir: Path) -> None:
        self.session = session
        self.library = library
        self.workdir = Path(workdir).resolve()
        self.variant: str | None = None

    def _raw_call(self, fn_name: str, variant: str) -> None:
        qualified = f"{fn_name}::{self.library}"
        if variant == "scheme-string":
            self.session.scheme_eval.eval(f"(%udf-on-demand {json.dumps(qualified)})")
        elif variant == "tui-quoted-string":
            self.session.tui.define.user_defined.execute_on_demand(json.dumps(qualified))
        else:
            raise ValueError(f"Unsupported execute-on-demand transport variant: {variant!r}")

    def probe(self, probe_fn: str, receipt_filename: str) -> dict[str, Any]:
        """Probe available transport variants until a fresh JSON receipt is confirmed on disk."""
        failures: list[dict[str, str]] = []
        receipt = self.workdir / receipt_filename
        for variant in ("scheme-string", "tui-quoted-string"):
            receipt.unlink(missing_ok=True)
            try:
                self._raw_call(probe_fn, variant)
                if not receipt.is_file():
                    raise RuntimeError(f"No fresh receipt produced at {receipt}")
                data = load_utf8_json(receipt)
                self.variant = variant
                data["execute_variant"] = variant
                return data
            except Exception as exc:
                failures.append({"variant": variant, "error": repr(exc)})
        raise RuntimeError(f"No verified on-demand transport for {probe_fn}::{self.library}: {failures!r}")

    def execute(self, fn_name: str, receipt_filename: str) -> dict[str, Any]:
        if self.variant is None:
            return self.probe(fn_name, receipt_filename)
        receipt = self.workdir / receipt_filename
        receipt.unlink(missing_ok=True)
        self._raw_call(fn_name, self.variant)
        if not receipt.is_file():
            raise RuntimeError(f"On-demand call {fn_name}::{self.library} produced no fresh receipt: {receipt}")
        return load_utf8_json(receipt)


def _decode_rp_hook_list(raw: Any) -> list[str]:
    if not isinstance(raw, (list, tuple)) or not all(isinstance(x, str) for x in raw):
        raise RuntimeError(f"Unexpected Fluent rp_vars hook list: {raw!r}")
    return [json.loads(x) if x.startswith('"') else x for x in raw]


def register_and_verify_udf_hooks(
    session: Any,
    library: str,
    udm_count: int,
    hooks: dict[str, str],
) -> dict[str, Any]:
    """Allocate UDMs and register UDF hooks across Fluent 25.1 (rp_vars/TUI) and 26.1 (settings API).

    Parameters
    ----------
    hooks:
        Mapping of hook kind ('initialization', 'adjust', 'execute_at_end') -> C UDF function name.
    """
    rp_map = {
        "initialization": "udf/init-fcns",
        "adjust": "udf/adjust-fcns",
        "execute_at_end": "udf/execute-at-end-fcns",
    }
    for k in hooks:
        if k not in rp_map:
            raise ValueError(f"Unsupported hook type {k!r}; expected one of {sorted(rp_map)}")

    cur_udm = session.rp_vars("udm/n-udm")
    zone_based = session.rp_vars("udm/enable-zone-based?")
    if cur_udm not in (0, udm_count) or zone_based is not False:
        raise RuntimeError(f"UDM allocation conflict: current={cur_udm!r}, zone_based={zone_based!r}, required={udm_count}")

    ud_settings = getattr(getattr(session, "settings", None), "setup", None)
    ud_iface = getattr(ud_settings, "user_defined", None)
    fn_hooks = getattr(ud_iface, "function_hooks", None)
    backend = "settings_api" if fn_hooks is not None else "legacy_tui_rpvars"

    if cur_udm == 0 and udm_count > 0:
        if fn_hooks is None:
            session.tui.define.user_defined.user_defined_memory(udm_count)
        else:
            ud_iface.memory.memory_locations.set_state(udm_count)

    if session.rp_vars("udm/n-udm") != udm_count:
        raise RuntimeError(f"Fluent read-back mismatch: expected {udm_count} UDMs, got {session.rp_vars('udm/n-udm')!r}")

    verified_hooks: dict[str, list[str]] = {}
    for kind, fn_name in hooks.items():
        var = rp_map[kind]
        expected = f"{fn_name}::{library}"
        existing = _decode_rp_hook_list(session.rp_vars(var))
        matches = [n for n in existing if n.split("::", 1)[0] == fn_name]
        if matches and matches != [expected]:
            raise RuntimeError(f"Conflicting {kind} hook already registered: {matches!r}")
        if not matches:
            updated = existing + [expected]
            if fn_hooks is None:
                session.rp_vars(var, [json.dumps(n) for n in updated])
            else:
                getattr(fn_hooks, kind).set_state(updated)
        # Mandatory read-back verification
        after = _decode_rp_hook_list(session.rp_vars(var))
        if expected not in after:
            raise RuntimeError(f"Hook {expected!r} failed native read-back in {var}: {after!r}")
        verified_hooks[kind] = after

    return {"backend": backend, "udm_count": udm_count, "hooks": verified_hooks}


def read_scalar_field_compat(session: Any, field_name: str, surface: str, node_value: bool = False) -> np.ndarray:
    """Read a scalar surface field across PyFluent 0.42+ (Request API) and older builds."""
    try:
        from ansys.fluent.core.fields.field_data_interfaces import ScalarFieldDataRequest

        resp = session.fields.field_data.get_field_data(
            ScalarFieldDataRequest(field_name=field_name, surfaces=[surface], node_value=node_value)
        )
        arr = np.asarray(resp[surface], dtype=np.float64).ravel()
    except ImportError:
        resp = session.field_data.get_scalar_field_data(field_name=field_name, surfaces=[surface], node_value=node_value)
        arr = np.asarray(resp[surface], dtype=np.float64).ravel()

    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise RuntimeError(f"Invalid or non-finite scalar field {field_name!r} on surface {surface!r}")
    return arr


def compute_hydrostatic_ideal_gas(
    z_coords_m: np.ndarray,
    cell_volumes_m3: np.ndarray,
    target_mean_p_abs_Pa: float,
    temperature_K: float,
    gas_constant_J_kgK: float = 287.058,
    gravity_m_s2: float = 9.81,
    operating_pressure_Pa: float = 101325.0,
) -> dict[str, np.ndarray]:
    """Compute discrete volume-weighted hydrostatic pressure & ideal-gas density fields.

    Guarantees that the volume-weighted discrete mean pressure matches `target_mean_p_abs_Pa`
    to machine precision — avoiding initial acoustic pressure waves when gravity is enabled.
    """
    z = np.asarray(z_coords_m, dtype=np.float64)
    vol = np.asarray(cell_volumes_m3, dtype=np.float64)
    if z.shape != vol.shape or z.size == 0 or np.any(vol <= 0):
        raise ValueError("z_coords_m and positive cell_volumes_m3 must have matching non-empty shape")

    exponent = -gravity_m_s2 * (z - float(np.mean(z))) / (gas_constant_J_kgK * temperature_K)
    shape = np.exp(exponent)
    mean_shape = float(np.average(shape, weights=vol))
    p_abs = target_mean_p_abs_Pa * shape / mean_shape
    p_gauge = p_abs - operating_pressure_Pa
    density = p_abs / (gas_constant_J_kgK * temperature_K)
    return {
        "p_abs_Pa": p_abs,
        "p_gauge_Pa": p_gauge,
        "density_kg_m3": density,
    }


def compile_udf_cross_platform(session: Any, library: str, sources: list[str], headers: list[str] | None = None) -> None:
    """Compile and load a Fluent C UDF library cleanly on Windows (built-in Clang) or Linux (GCC)."""
    if sys.platform == "win32":
        session.tui.define.user_defined.use_built_in_compiler("yes")
    src_str = " ".join(sources)
    hdr_str = " ".join(headers or [])
    session.tui.define.user_defined.compiled_functions("compile", library, "yes", src_str, "", hdr_str, "")
    session.tui.define.user_defined.compiled_functions("load", library)
