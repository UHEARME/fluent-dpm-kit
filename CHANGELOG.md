# Changelog

## v1.0.0 (2026-12-23)

- Initial release candidate prepared under the MIT License.
- Added static Fluent two-phase C UDF linter (`DPM001`, `DPM002`, `UDF001`, `MPI001`, `MPI002`, `IO001`).
- Added offline license-free Fluent CFF `.dat.h5` parcel, Sauter $D_{32}$, dilute-regime $\alpha_d$, silent zero-thermal-coupling, and mass closure auditor.
- Added anti-false-convergence transcript parser, per-step & stage-integrated conservation gates, and 4-panel diagnostic PNG dashboard renderer.
- Added cross-version PyFluent 25.1 / 26.1 compatibility utilities (`OnDemandBridge`, UDM/hook read-back registrar, field data reader, hydrostatic ideal-gas initializer).
- Added pure-Python 2D channel, 3D structured box, and 3D tetrahedral Fluent ASCII `.msh` writers plus 3 clean C UDF reference templates.
