"""Static linter for Ansys Fluent C UDFs targeting Euler-Lagrange droplet-gas two-phase traps."""
from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
import re
from typing import Any


@dataclass(frozen=True)
class Finding:
    rule_id: str
    severity: str  # ERROR | WARNING
    line: int
    symbol: str
    message: str
    fix: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


DEFINE_MACRO_RE = re.compile(
    r"^\s*(DEFINE_(?:SOURCE|ADJUST|INIT|PROFILE|ON_DEMAND|EXECUTE_AT_END|GRID_MOTION|"
    r"PROPERTY|SPECIFIC_HEAT|DPM_PROPERTY|DPM_BC|DPM_DRAG|DPM_BODY_FORCE|"
    r"DPM_INJECTION_INIT|DPM_SCALAR_UPDATE|DPM_HEAT_MASS|RW_HDF_FILE))\s*\(([^)]*)\)(.*)$"
)

HARDCODED_PATH_RE = re.compile(r'"(?:[A-Za-z]:[/\\]|/home/[^"/]+/|/work/[^"/]+/)')


def _strip_comments_preserve_lines(source: str) -> str:
    """Replace C block and line comments with spaces while preserving line numbers."""
    def _repl(match: re.Match[str]) -> str:
        text = match.group(0)
        return re.sub(r"[^\n]", " ", text)

    return re.sub(r"/\*[\s\S]*?\*/|//[^\n]*", _repl, source)


def _extract_macro_blocks(clean_source: str) -> list[dict[str, Any]]:
    """Locate each DEFINE_* macro header and its brace-delimited body."""
    lines = clean_source.splitlines()
    blocks: list[dict[str, Any]] = []
    n = len(lines)
    i = 0
    while i < n:
        m = DEFINE_MACRO_RE.match(lines[i])
        if not m:
            i += 1
            continue
        macro = m.group(1)
        args = [a.strip() for a in m.group(2).split(",")]
        symbol = args[0] if args else macro
        trailing = m.group(3).strip()
        start_line = i + 1

        # Find opening brace and matching closing brace
        depth = 0
        opened = False
        body_lines: list[str] = []
        j = i
        while j < n:
            ln = lines[j]
            body_lines.append(ln)
            for ch in ln:
                if ch == "{":
                    depth += 1
                    opened = True
                elif ch == "}":
                    depth -= 1
            if opened and depth == 0:
                break
            j += 1

        blocks.append({
            "macro": macro,
            "symbol": symbol,
            "start_line": start_line,
            "end_line": j + 1,
            "trailing": trailing,
            "header_line": lines[i],
            "body": "\n".join(body_lines),
        })
        i = j + 1
    return blocks


def lint_udf_source(source: str, filename: str = "<memory>") -> list[Finding]:
    """Run all two-phase & Linux/MPI Fluent UDF static checks on C source text."""
    findings: list[Finding] = []
    clean = _strip_comments_preserve_lines(source)
    lines = clean.splitlines()
    blocks = _extract_macro_blocks(clean)

    # Rule UDF001: Single-line DEFINE_* body breaks Linux Fluent udf_names.c symbol parser
    for blk in blocks:
        trailing = blk["trailing"]
        # Allow bare '{' on same line ONLY if there are no statements/return/closing '}' on the same line
        if trailing and trailing != "{":
            findings.append(
                Finding(
                    rule_id="UDF001",
                    severity="ERROR",
                    line=blk["start_line"],
                    symbol=blk["symbol"],
                    message=(
                        f"{blk['macro']}({blk['symbol']}) puts body tokens on the macro declaration line "
                        f"({trailing[:48]!r}). Linux Fluent's udf_names.c generator can fail to parse single-line UDF definitions."
                    ),
                    fix="Place the DEFINE_*(...) header on its own line and start '{' and the function body on subsequent lines.",
                )
            )

    # Rule DPM001: DEFINE_DPM_PROPERTY for specific heat must also assign particle enthalpy!
    for blk in blocks:
        if blk["macro"] != "DEFINE_DPM_PROPERTY":
            continue
        sym_low = blk["symbol"].lower()
        body = blk["body"]
        looks_like_cp = bool(re.search(r"(?:^|_)cp(?:$|_)|heat|spec_heat|specific_heat", sym_low)) or (
            "cp" in body.lower() and not re.search(r"rho|dens|visc|cond|sigma|surf", sym_low)
        )
        if looks_like_cp:
            sets_enthalpy = bool(re.search(r"->\s*enthalpy\s*=|TP_ENTHALPY\s*\([^)]*\)\s*=", body))
            if not sets_enthalpy:
                findings.append(
                    Finding(
                        rule_id="DPM001",
                        severity="ERROR",
                        line=blk["start_line"],
                        symbol=blk["symbol"],
                        message=(
                            f"DEFINE_DPM_PROPERTY({blk['symbol']}) appears to compute droplet specific heat (Cp) "
                            "without assigning p->enthalpy = integral(T_REF, T, Cp dT). Fluent will update droplet "
                            "temperature visually while silently emitting ZERO gas-phase thermal source (SV_DPMS_ENERGY = 0)!"
                        ),
                        fix=(
                            "Integrate Cp(theta, p) from Fluent's runtime reference temperature (T_REF / TP_TREF) to T "
                            "and assign tp->enthalpy (or p->enthalpy) before returning Cp."
                        ),
                    )
                )

    # Rule DPM002: DEFINE_DPM_BC capture accumulator without unsteady re-tracking trial guard
    for blk in blocks:
        if blk["macro"] != "DEFINE_DPM_BC":
            continue
        body = blk["body"]
        is_trapping = bool(re.search(r"P_FL_TRAPPED|PATH_END|PATH_ABORT", body))
        accumulates = bool(re.search(r"\+=\s*[^;]*(?:TP_MASS|mass|heat|enthalpy)", body))
        has_trial_guard = bool(re.search(r"\bN_ITER\b|\bN_TIME\b", body))
        if is_trapping and accumulates and not has_trial_guard:
            findings.append(
                Finding(
                    rule_id="DPM002",
                    severity="WARNING",
                    line=blk["start_line"],
                    symbol=blk["symbol"],
                    message=(
                        f"DEFINE_DPM_BC({blk['symbol']}) accumulates captured droplet mass/heat without tracking "
                        "(N_TIME, N_ITER). Unsteady two-way DPM re-tracks particles across inner iterations, which can "
                        "double-count or retain aborted trial captures."
                    ),
                    fix=(
                        "Buffer capture events keyed by (N_TIME, N_ITER, injection, TP_ID, TP_TIME_OF_BIRTH), "
                        "reset the trial buffer on a new iteration, and commit once at accepted step end."
                    ),
                )
            )

    # Rule MPI001: Face loop integration missing PRINCIPAL_FACE_P(f, t) guard
    for blk in blocks:
        body = blk["body"]
        if "begin_f_loop" in body and re.search(r"F_AREA|F_FLUX|F_HFLUX|\+=", body):
            if "PRINCIPAL_FACE_P" not in body:
                findings.append(
                    Finding(
                        rule_id="MPI001",
                        severity="WARNING",
                        line=blk["start_line"],
                        symbol=blk["symbol"],
                        message=(
                            f"{blk['macro']}({blk['symbol']}) integrates inside begin_f_loop without PRINCIPAL_FACE_P(f, t). "
                            "In parallel MPI runs, shared partition faces will be double-counted."
                        ),
                        fix="Add `#if RP_NODE` `if (!PRINCIPAL_FACE_P(f, t)) continue;` `#endif` inside the face loop.",
                    )
                )

    # Rule MPI002: Parallel PRF_GR* reduction outside #if RP_NODE guard
    in_rp_node = 0
    for idx, ln in enumerate(lines, 1):
        stripped = ln.strip()
        if re.match(r"#\s*if(?:def)?\s+RP_NODE\b", stripped):
            in_rp_node += 1
        elif re.match(r"#\s*endif\b", stripped) and in_rp_node > 0:
            in_rp_node -= 1
        elif re.search(r"\bPRF_G[RI](?:SUM|HIGH|LOW)1?\s*\(", ln) and in_rp_node == 0:
            findings.append(
                Finding(
                    rule_id="MPI002",
                    severity="WARNING",
                    line=idx,
                    symbol=Path(filename).name,
                    message="Parallel reduction macro PRF_G* called outside an explicit `#if RP_NODE` guard.",
                    fix="Wrap PRF_GRSUM1 / PRF_GRHIGH1 / PRF_GISUM1 calls inside `#if RP_NODE ... #endif` for serial+parallel portability.",
                )
            )

    # Rule IO001: Hardcoded OS-specific absolute paths break HPC portability
    for idx, ln in enumerate(lines, 1):
        if HARDCODED_PATH_RE.search(ln):
            findings.append(
                Finding(
                    rule_id="IO001",
                    severity="WARNING",
                    line=idx,
                    symbol=Path(filename).name,
                    message=f"Hardcoded absolute path in UDF breaks Linux/Windows HPC portability: {ln.strip()[:72]}",
                    fix="Use relative working-directory paths (e.g., 'outputs/metrics.csv') or configure paths via a runtime control file.",
                )
            )

    return sorted(findings, key=lambda f: (0 if f.severity == "ERROR" else 1, f.line, f.rule_id))


def lint_udf_file(path: Path) -> dict[str, Any]:
    src_path = Path(path).resolve()
    source = src_path.read_text(encoding="utf-8", errors="replace")
    findings = lint_udf_source(source, filename=str(src_path))
    errors = sum(1 for f in findings if f.severity == "ERROR")
    warnings = sum(1 for f in findings if f.severity == "WARNING")
    return {
        "file": str(src_path),
        "status": "FAIL" if errors else ("WARN" if warnings else "PASS"),
        "errors": errors,
        "warnings": warnings,
        "findings": [f.to_dict() for f in findings],
    }
