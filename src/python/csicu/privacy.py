"""Privacy guards (hard assertions) and post-run output audit for the CSICU pipeline.

Red lines enforced in code:
  1. Development / mock runs can never touch ``/Users/z/Desktop/private_hospital_data``.
  2. Patient-level pandas objects can never be rendered to stdout/logs (``head``/``tail``/
     ``repr``/``to_string``... raise ``PrivacyViolation``).
  3. Everything written to ``outdir`` must be cohort-level aggregates; an automated audit
     (``csicu_privacy_audit.json``) scans every output for patient IDs, raw timestamps,
     extrema (min/max) fields, forbidden identifier keys and (optionally) small cells.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from pathlib import Path
from typing import Iterable

import pandas as pd

from .schema import MOCK_DIR, PROTECTED_PRIVATE_DIR, REPO_ROOT


class PrivacyViolation(RuntimeError):
    """Raised whenever an operation would breach the DUA / hospital privacy red lines."""


# ---------------------------------------------------------------------------
# 1. Path guards
# ---------------------------------------------------------------------------
def _is_within(child: Path, parent: Path) -> bool:
    try:
        child.resolve().relative_to(parent.resolve())
        return True
    except ValueError:
        return False


def normalise_xlsx_path(raw: str | Path) -> Path:
    """Accept ``--input`` with or without the ``.xlsx`` suffix."""
    p = Path(str(raw)).expanduser()
    if p.suffix.lower() != ".xlsx":
        cand = p.with_name(p.name + ".xlsx")
        if cand.exists() or not p.exists():
            p = cand
    return p


def assert_input_allowed(mode: str, input_path: Path) -> None:
    resolved = input_path.expanduser().resolve()
    if mode == "mock":
        assert not _is_within(resolved, PROTECTED_PRIVATE_DIR), (
            "PRIVACY RED LINE: mock/development mode may never access the protected hospital directory."
        )
        if _is_within(resolved, PROTECTED_PRIVATE_DIR):  # defence in depth if asserts are stripped (-O)
            raise PrivacyViolation("mock mode attempted to access the protected hospital directory")
        if not _is_within(resolved, MOCK_DIR):
            raise PrivacyViolation(f"mock mode only accepts synthetic workbooks under {MOCK_DIR}")
    elif mode == "real":
        if _is_within(resolved, MOCK_DIR):
            raise PrivacyViolation("real mode refuses synthetic workbooks under data/mock/")
    else:
        raise ValueError(f"unknown mode {mode!r}")
    if resolved.suffix.lower() != ".xlsx":
        raise ValueError("input must be an .xlsx workbook")
    if not resolved.is_file():
        raise FileNotFoundError("input workbook not found (path withheld from logs)")


def assert_outdir_allowed(mode: str, outdir: Path) -> None:
    resolved = outdir.expanduser().resolve()
    if _is_within(resolved, MOCK_DIR):
        raise PrivacyViolation("outdir may not live inside data/mock/ (synthetic inputs only)")
    if mode == "mock" and _is_within(resolved, PROTECTED_PRIVATE_DIR):
        raise PrivacyViolation("mock mode may never write into the protected hospital directory")
    if mode == "real" and _is_within(resolved, REPO_ROOT / "src"):
        raise PrivacyViolation("outdir may not live inside the source tree")


# ---------------------------------------------------------------------------
# 2. Print guard: patient-level frames can never be rendered
# ---------------------------------------------------------------------------
_GUARDED_METHODS = ("head", "tail", "to_string", "to_markdown", "to_html", "sample")
_ORIGINALS: dict[tuple[type, str], object] = {}


def _blocked(name: str):
    def _raise(self, *args, **kwargs):  # noqa: ANN001
        raise PrivacyViolation(
            f"PRIVACY RED LINE: DataFrame/Series.{name}() is disabled inside the CSICU pipeline "
            "(no patient-level rows may be displayed or logged)."
        )

    return _raise


def install_dataframe_print_guard() -> None:
    for cls in (pd.DataFrame, pd.Series):
        for name in _GUARDED_METHODS + ("__repr__", "__str__", "_repr_html_"):
            if not hasattr(cls, name):
                continue
            key = (cls, name)
            if key not in _ORIGINALS:
                _ORIGINALS[key] = getattr(cls, name)
            setattr(cls, name, _blocked(name))


def uninstall_dataframe_print_guard() -> None:
    for (cls, name), fn in list(_ORIGINALS.items()):
        setattr(cls, name, fn)
    _ORIGINALS.clear()


# ---------------------------------------------------------------------------
# 3. Small-cell masking helper (shared semantics with R: 1..9 -> "<10")
# ---------------------------------------------------------------------------
def mask_count(n: int, enabled: bool, threshold: int = 10) -> int | str:
    n = int(n)
    if enabled and 0 < n < threshold:
        return f"<{threshold}"
    return n


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 4. Post-run output audit
# ---------------------------------------------------------------------------
ALLOWED_SUFFIXES = {".csv", ".json", ".pdf", ".png"}
FORBIDDEN_KEY_TOKENS = {
    "patient_id", "patientid", "mrn", "subject_id", "hadm_id", "stay_id", "cohort_stay_id",
    "patientunitstayid", "uniquepid", "name", "id_card", "phone", "intime", "outtime",
    "icu_intime", "icu_outtime", "crrt_start_time", "outcome_datetime", "datetime", "birth",
}
EXTREMA_TOKENS = {"min", "max", "minimum", "maximum", "range", "extreme"}
EXTREMA_ALLOWLIST = {"min_avepp", "min_class_pct", "min_class_proportion_pct"}
DATETIME_RE = re.compile(r"\b(19|20)\d{2}[-/.](0?[1-9]|1[0-2])[-/.](0?[1-9]|[12]\d|3[01])[ T]\d{1,2}:\d{2}")
TIMESTAMP_KEYS_ALLOWED = {"generated_at_utc", "audited_at_utc", "run_started_utc", "run_finished_utc"}
COUNT_KEY_RE = re.compile(r"(^n$|^n_|_n$|_n_|count|events|masked)", re.IGNORECASE)
STRUCTURAL_COUNT_KEYS = {"n_extra_columns_dropped", "n_template_columns_detected", "expected_template_columns"}
N_PCT_CELL_RE = re.compile(r"^\s*([1-9])\s*\(\s*\d")  # "k (p%)" with 1 <= k <= 9


def _key_violations(key: str) -> list[str]:
    k = str(key).strip().lower()
    out = []
    tokens = set(re.split(r"[^a-z0-9]+", k))
    if k in FORBIDDEN_KEY_TOKENS or tokens & {"intime", "outtime", "mrn", "datetime"} or "patient_id" in k:
        out.append(f"identifier/timestamp key '{key}'")
    if k not in EXTREMA_ALLOWLIST and tokens & EXTREMA_TOKENS:
        out.append(f"extrema key '{key}'")
    return out


def _walk_json(obj, path: str = ""):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield ("key", f"{path}/{k}", k, None)
            yield from _walk_json(v, f"{path}/{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from _walk_json(v, f"{path}[{i}]")
    else:
        yield ("value", path, path.rsplit("/", 1)[-1], obj)


def _small_cell(value) -> bool:
    if isinstance(value, bool):
        return False
    try:
        f = float(value)
    except (TypeError, ValueError):
        return False
    return f.is_integer() and 0 < f < 10


def audit_output_directory(
    outdir: Path,
    patient_ids: Iterable[str],
    sensitive_timestamps: Iterable[str],
    private_path_strings: Iterable[str],
    mask_small_cells: bool,
    temp_dir_removed: bool,
) -> dict:
    outdir = Path(outdir)
    ids = {str(x).strip() for x in patient_ids if str(x).strip()}
    # Short pure-numeric IDs (e.g. "7") collide with legitimate counts; scan only robust tokens.
    scan_ids = {x for x in ids if (not x.isdigit()) or len(x) >= 5}
    ts_set = {str(t) for t in sensitive_timestamps if str(t)}
    priv_strings = {s for s in private_path_strings if s}

    files_report = []
    violations: list[str] = []
    warnings: list[str] = []
    small_cells_found = 0
    small_cell_locations: list[str] = []

    for f in sorted(outdir.rglob("*")):
        if f.is_dir():
            continue
        rel = str(f.relative_to(outdir))
        rec = {"file": rel, "bytes": f.stat().st_size, "sha256": sha256_file(f), "checks": []}
        if f.suffix.lower() not in ALLOWED_SUFFIXES:
            violations.append(f"{rel}: disallowed file type (only aggregate CSV/JSON/PDF/PNG permitted)")
            files_report.append(rec)
            continue
        if f.suffix.lower() in {".csv", ".json"}:
            text = f.read_text(encoding="utf-8", errors="replace")
            file_viol: list[str] = []
            tokens = set(re.split(r"[\s,;:\"'\[\]{}()=|]+", text))
            hit_ids = scan_ids & tokens
            if hit_ids:
                file_viol.append(f"{len(hit_ids)} patient-identifier token(s) found")
            for s in priv_strings:
                if s in text:
                    file_viol.append("protected input path string leaked")
            for t in ts_set:
                if t and t in text:
                    file_viol.append("raw clinical timestamp leaked")
                    break
            if f.suffix.lower() == ".csv":
                rows = list(csv.reader(io.StringIO(text)))
                header = rows[0] if rows else []
                for h in header:
                    file_viol.extend(_key_violations(h))
                if DATETIME_RE.search(text):
                    file_viol.append("datetime-like string present in CSV")
                for r in rows[1:]:
                    row_is_count = any(str(c).strip().endswith(", n") for c in r)
                    for h, v in zip(header, r):
                        if (COUNT_KEY_RE.search(h) or row_is_count) and _small_cell(v):
                            small_cells_found += 1
                            small_cell_locations.append(f"{rel}:{h}")
                        elif N_PCT_CELL_RE.match(str(v)):
                            small_cells_found += 1
                            small_cell_locations.append(f"{rel}:{h}")
            else:
                try:
                    obj = json.loads(text)
                except json.JSONDecodeError:
                    file_viol.append("invalid JSON")
                    obj = {}
                for kind, path, key, val in _walk_json(obj):
                    if kind == "key":
                        file_viol.extend(_key_violations(key))
                    else:
                        if isinstance(val, str) and DATETIME_RE.search(val) and key not in TIMESTAMP_KEYS_ALLOWED:
                            file_viol.append(f"datetime-like value at {path}")
                        if COUNT_KEY_RE.search(str(key)) and _small_cell(val) and "threshold" not in str(key) and str(key) not in STRUCTURAL_COUNT_KEYS:
                            small_cells_found += 1
                            small_cell_locations.append(f"{rel}:{path}")
            rec["checks"] = sorted(set(file_viol)) or ["PASS"]
            violations.extend(f"{rel}: {v}" for v in sorted(set(file_viol)))
        else:
            data = f.read_bytes()
            fviol = []
            for s in priv_strings:
                if s.encode("utf-8") in data:
                    fviol.append("protected input path string embedded in figure metadata")
            for pid in scan_ids:
                if pid.encode("utf-8") in data:
                    fviol.append("patient identifier embedded in figure bytes")
                    break
            rec["checks"] = fviol or ["PASS (rendered exclusively from audited Figure_CSICU_Source_Data.csv)"]
            violations.extend(f"{rel}: {v}" for v in fviol)
        files_report.append(rec)

    if small_cells_found:
        msg = f"{small_cells_found} count cell(s) with 1 <= n <= 9 detected"
        if mask_small_cells:
            violations.append(msg + " despite --mask-small-cells")
        else:
            warnings.append(msg + " (small-cell masking not requested; review before external sharing)")
    if not temp_dir_removed:
        violations.append("secure patient-level temporary hand-off directory was not removed")

    return {
        "overall_status": "PASS" if not violations else "FAIL",
        "mask_small_cells_requested": bool(mask_small_cells),
        "small_cell_threshold": 10,
        "n_files_audited": len(files_report),
        "patient_id_value_scan": {
            "n_ids_scanned": len(scan_ids),
            "n_ids_skipped_short_numeric": len(ids) - len(scan_ids),
        },
        "checks_performed": [
            "allowed file types only (CSV/JSON/PDF/PNG)",
            "no patient identifier tokens in any text output",
            "no raw clinical timestamps / datetime strings",
            "no identifier or extrema (min/max/range) column or key names",
            "no protected input path string in any output (incl. figure bytes)",
            "small-cell (1-9) count scan",
            "secure temporary patient-level hand-off directory deleted",
        ],
        "violations": violations,
        "warnings": warnings,
        "small_cell_locations_file_and_field": sorted(set(small_cell_locations))[:200],
        "files": files_report,
    }
