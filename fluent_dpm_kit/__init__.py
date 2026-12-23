"""fluent-dpm-kit: Production-grade Ansys Fluent Euler-Lagrange (Droplet-Gas Two-Phase) CFD Toolkit."""

__version__ = "1.0.0"

from .udf_lint import Finding, lint_udf_file, lint_udf_source
from .h5_audit import audit_fluent_h5
from .conservation_gate import (
    ConservationPolicy,
    evaluate_monitor_csv,
    evaluate_step,
    parse_fluent_transcript,
)
from .mesh_builder import write_2d_channel_msh, write_3d_box_msh, write_3d_tet_msh

__all__ = [
    "__version__",
    "Finding",
    "lint_udf_file",
    "lint_udf_source",
    "audit_fluent_h5",
    "ConservationPolicy",
    "evaluate_step",
    "evaluate_monitor_csv",
    "parse_fluent_transcript",
    "write_2d_channel_msh",
    "write_3d_box_msh",
    "write_3d_tet_msh",
]
