"""Comprehensive offline unit tests for fluent-dpm-kit (zero Fluent license required)."""
from __future__ import annotations

import json
from pathlib import Path
import sys
import tempfile
import unittest

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from fluent_dpm_kit.conservation_gate import (
    ConservationPolicy,
    evaluate_monitor_csv,
    evaluate_step,
    parse_fluent_transcript,
)
from fluent_dpm_kit.diagnostics_plot import render_diagnostic_dashboard
from fluent_dpm_kit.h5_audit import audit_fluent_h5
from fluent_dpm_kit.mesh_builder import write_2d_channel_msh, write_3d_box_msh, write_3d_tet_msh
from fluent_dpm_kit.pyfluent_compat import (
    OnDemandBridge,
    compute_hydrostatic_ideal_gas,
    ensure_ascii_workdir,
    register_and_verify_udf_hooks,
)
from fluent_dpm_kit.udf_lint import lint_udf_file, lint_udf_source


class FluentDpmKitTests(unittest.TestCase):
    def test_udf_linter_catches_all_critical_two_phase_traps(self) -> None:
        buggy_udf = r'''
#include "udf.h"
#include "dpm.h"
DEFINE_SOURCE(bad_src, c, t, dS, eqn){ dS[eqn]=0; return 1.0; }
DEFINE_DPM_PROPERTY(drop_cp, c, t, p, T)
{
    return 4180.0;
}
DEFINE_DPM_BC(bad_capture, p, t, f, normal, dim)
{
    local_mass += TP_MASS(p) * TP_N(p);
    MARK_TP(p, P_FL_TRAPPED);
    return PATH_END;
}
DEFINE_ON_DEMAND(bad_flux)
{
    FILE *fp = fopen("D:/private/out.csv", "w");
    real q = 0;
    begin_f_loop(f, t)
    {
        q += F_HFLUX(f, t);
    }
    end_f_loop(f, t)
    q = PRF_GRSUM1(q);
}
'''
        findings = lint_udf_source(buggy_udf, "buggy.c")
        rule_ids = {f.rule_id for f in findings}
        self.assertIn("UDF001", rule_ids)
        self.assertIn("DPM001", rule_ids)
        self.assertIn("DPM002", rule_ids)
        self.assertIn("MPI001", rule_ids)
        self.assertIn("MPI002", rule_ids)
        self.assertIn("IO001", rule_ids)

    def test_shipped_udf_templates_pass_linter_cleanly(self) -> None:
        templates = sorted((ROOT / "templates" / "udf").glob("*.c"))
        self.assertEqual(len(templates), 3)
        for path in templates:
            res = lint_udf_file(path)
            self.assertEqual(res["status"], "PASS", f"{path.name} failed lint: {res}")

    def test_h5_audit_detects_silent_zero_thermal_coupling_and_computes_d32(self) -> None:
        with tempfile.TemporaryDirectory(prefix="fdpm-h5-") as td:
            p_bad = Path(td) / "silent_bug.dat.h5"
            with h5py.File(p_bad, "w") as f:
                g = f.create_group("results/1/phase-1/particles/nozzle_1")
                g.create_dataset("mass", data=np.array([1e-8, 2e-8]))
                g.create_dataset("number_in_parcel", data=np.array([1000.0, 1000.0]))
                g.create_dataset("diameter", data=np.array([2.0e-4, 4.0e-4]))
                g.create_dataset("temperature", data=np.array([300.0, 305.0]))
                f["results/1"].attrs["flow-time"] = 1.0
                f.create_dataset("results/1/phase-1/cells/SV_DPMS_CONCENTRATION/1", data=np.array([5.0, 12.0]))
                f.create_dataset("results/1/phase-1/cells/SV_DPMS_ENERGY/1", data=np.zeros(2))
                f.create_dataset("results/1/phase-1/cells/SV_DPMS_XMOM/1", data=np.array([0.4, -0.2]))
                f.create_dataset("results/1/phase-1/cells/SV_T/1", data=np.array([340.0, 342.0]))

            res = audit_fluent_h5(p_bad, expected_injection_rate_kg_s=3e-5, captured_mass_kg=0.0)
            self.assertEqual(res["status"], "FAIL")
            self.assertTrue(any("SILENT_ZERO_THERMAL_COUPLING" in a for a in res["anomalies"]))
            self.assertEqual(res["active_parcels"], 2)
            self.assertAlmostEqual(res["active_mass_kg"], 3e-5, places=10)
            # Sauter D32 of [200, 400] um equal counts = (200^3 + 400^3)/(200^2 + 400^2) = 360.0 um
            self.assertAlmostEqual(res["sauter_d32_um"], 360.0, places=2)
            self.assertTrue(res["inventory_closure"]["closure_pass_1pct"])

    def test_transcript_parser_ignores_duplicate_converged_banner_and_catches_errors(self) -> None:
        log = """
Flow time = 0.01s, time step = 1
  iter  continuity  x-velocity  y-velocity  z-velocity     energy
     1  1.0000e-02  5.0000e-03  5.0000e-03  5.0000e-03  1.0000e-05
     2  4.0000e-04  2.0000e-04  2.0000e-04  2.0000e-04  2.0000e-07
!   2 solution is converged
Flow time = 0.02s, time step = 2
!   2 solution is converged
  iter  continuity  x-velocity  y-velocity  z-velocity     energy
     3  5.0000e-03  4.0000e-03  4.0000e-03  4.0000e-03  2.0000e-05
"""
        parsed = parse_fluent_transcript(log)
        self.assertEqual(parsed["total_steps"], 2)
        self.assertEqual(parsed["converged_steps"], 1)
        self.assertEqual(parsed["raw_converged_banner_count"], 2)
        self.assertEqual(parsed["false_banner_inflation"], 1)
        self.assertEqual(parsed["unconverged_step_numbers"], [2])
        self.assertEqual(parsed["status"], "FAIL")

    def test_conservation_step_gate_and_dashboard(self) -> None:
        bad_step = {
            "residual_continuity": 2e-3,
            "residual_x_velocity": 1e-4,
            "residual_y_velocity": 1e-4,
            "residual_z_velocity": 1e-4,
            "residual_energy": 1e-7,
            "gas_mass_relative_drift": 5e-4,
            "dpm_energy_mismatch_W": 450.0,
            "q_droplet_inventory_W": 1000.0,
        }
        errs = evaluate_step(bad_step)
        self.assertGreaterEqual(len(errs), 3)

        from examples.run_offline_showcase import build_demo_monitor_csv

        with tempfile.TemporaryDirectory(prefix="fdpm-dash-") as td:
            csv_p = Path(td) / "mon.csv"
            png_p = Path(td) / "dash.png"
            build_demo_monitor_csv(csv_p, n_steps=30, dt=0.01)
            rep = evaluate_monitor_csv(csv_p, ConservationPolicy(dt_s=0.01), expected_end_time_s=0.30)
            self.assertEqual(rep["status"], "PASS")
            dash = render_diagnostic_dashboard(csv_p, png_p)
            self.assertTrue(png_p.is_file())
            self.assertEqual(dash["verdict"]["status"], "PASS")

    def test_pyfluent_compat_bridge_hooks_and_hydrostatic_init(self) -> None:
        # 1. Hydrostatic initialization preserves exact volume-weighted mean pressure
        z = np.linspace(0.0, 2.0, 50)
        vol = np.full_like(z, 0.01)
        prof = compute_hydrostatic_ideal_gas(z, vol, target_mean_p_abs_Pa=5.0e5, temperature_K=310.0)
        self.assertAlmostEqual(float(np.average(prof["p_abs_Pa"], weights=vol)), 5.0e5, places=6)
        self.assertGreater(prof["p_abs_Pa"][0], prof["p_abs_Pa"][-1])

        # 2. ASCII guard rejects non-ASCII Windows paths
        with self.assertRaises(ValueError):
            ensure_ascii_workdir(Path("C:/tmp/喷淋_test"))

        # 3. Mock Fluent 25.1 session (rp_vars + quoted TUI fallback)
        with tempfile.TemporaryDirectory(prefix="fdpm-mock-") as td:
            work = Path(td)

            class FakeSession:
                def __init__(self) -> None:
                    self._rp = {
                        "udm/n-udm": 0,
                        "udm/enable-zone-based?": False,
                        "udf/init-fcns": [],
                        "udf/adjust-fcns": [],
                        "udf/execute-at-end-fcns": [],
                    }
                    self.scheme_eval = type("SE", (), {"eval": lambda _s, _c: (_ for _ in ()).throw(RuntimeError("no scheme"))})()

                    def _exec_od(arg: str) -> None:
                        if arg.startswith('"'):
                            (work / "runtime.json").write_text(json.dumps({"ranks": 4}), encoding="utf-8")

                    def _udm(n: int) -> None:
                        self._rp["udm/n-udm"] = n

                    ud = type("UD", (), {"execute_on_demand": staticmethod(_exec_od), "user_defined_memory": staticmethod(_udm)})()
                    self.tui = type("TUI", (), {"define": type("DEF", (), {"user_defined": ud})()})()

                def rp_vars(self, key: str, val=None):
                    if val is not None:
                        self._rp[key] = val
                    return self._rp[key]

            sess = FakeSession()
            bridge = OnDemandBridge(sess, "libdpm", work)
            receipt = bridge.probe("probe_rt", "runtime.json")
            self.assertEqual(receipt["ranks"], 4)
            self.assertEqual(receipt["execute_variant"], "tui-quoted-string")

            hook_res = register_and_verify_udf_hooks(
                sess,
                "libdpm",
                udm_count=4,
                hooks={"initialization": "dpm_occ_init", "adjust": "dpm_occ_adjust", "execute_at_end": "dpm_occ_commit"},
            )
            self.assertEqual(hook_res["backend"], "legacy_tui_rpvars")
            self.assertEqual(hook_res["udm_count"], 4)

    def test_parametric_fluent_ascii_mesh_builders(self) -> None:
        with tempfile.TemporaryDirectory(prefix="fdpm-msh-") as td:
            m2 = write_2d_channel_msh(Path(td) / "ch.msh", nx=10, ny=4)
            self.assertEqual(m2["cells"], 40)
            self.assertIn("(45 (1 fluid gas)())", (Path(td) / "ch.msh").read_text(encoding="ascii"))

            m3 = write_3d_box_msh(Path(td) / "box.msh", nx=3, ny=3, nz=4, lx=0.3, ly=0.3, lz=0.4)
            self.assertEqual(m3["cells"], 36)
            self.assertAlmostEqual(m3["volume_m3"], 0.036, places=6)

            # Single right-angle tetrahedron volume = 1/6
            nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float)
            tets = np.array([[1, 2, 3, 4]], dtype=int)
            mt = write_3d_tet_msh(Path(td) / "tet.msh", nodes, tets, bottom_z_m=0.0)
            self.assertAlmostEqual(mt["volume_m3"], 1.0 / 6.0, places=9)


if __name__ == "__main__":
    unittest.main()
