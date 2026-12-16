#!/usr/bin/env python3
"""Phase 0 Forensic Inspector for Statistical Analysis & SQLite Inputs.

Inventories /input/, preserves immutable raw snapshots with SHA-256 checksums,
parses case.json / output_contract, and inspects both tabular files
(CSV/TSV/JSON/JSONL) and SQLite databases (read-only URI ?mode=ro) for schema,
storage types, missingness, exact duplicates, IQR outliers, and zero-variance
fields using Python standard library only.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import shutil
import sqlite3
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

ENGINE_VERSION = "1.0.0"

MISSING_TOKENS = {
    "", "na", "n/a", "nan", "null", "none", "nr", "not reported",
    "not available", "missing", "-", "--", "—", "?", "nd", "n.d.",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def percentile_linear(sorted_vals: List[float], q: float) -> float:
    n = len(sorted_vals)
    if n == 0:
        return math.nan
    if n == 1:
        return sorted_vals[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = int(math.ceil(pos))
    if lo == hi:
        return sorted_vals[lo]
    return sorted_vals[lo] + (pos - lo) * (sorted_vals[hi] - sorted_vals[lo])


def profile_rows(headers: List[str], rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    n_rows = len(rows)
    # Count exact row duplicates across all columns
    sigs = [tuple("" if r.get(h) is None else str(r.get(h)) for h in headers) for r in rows]
    sig_counts = Counter(sigs)
    dup_groups = sum(1 for c in sig_counts.values() if c > 1)
    dup_extra_rows = sum(c - 1 for c in sig_counts.values() if c > 1)

    col_profiles: List[Dict[str, Any]] = []
    for h in headers:
        raw_vals = [r.get(h) for r in rows]
        n_null_py = sum(1 for v in raw_vals if v is None)
        missing_count = 0
        non_missing_strs: List[str] = []
        numeric_vals: List[float] = []
        non_numeric_tokens: Counter[str] = Counter()
        py_types: Counter[str] = Counter()

        for v in raw_vals:
            if v is None:
                missing_count += 1
                py_types["None"] += 1
                continue
            py_types[type(v).__name__] += 1
            s = str(v).strip()
            if s.lower() in MISSING_TOKENS:
                missing_count += 1
                continue
            non_missing_strs.append(s)
            try:
                fv = float(s.replace(",", "")) if not isinstance(v, (int, float)) else float(v)
                if math.isfinite(fv):
                    numeric_vals.append(fv)
                else:
                    non_numeric_tokens[s] += 1
            except ValueError:
                non_numeric_tokens[s] += 1

        n_valid = len(non_missing_strs)
        distinct_vals = len(set(non_missing_strs))
        is_numeric_like = n_valid > 0 and (len(numeric_vals) / n_valid) >= 0.85

        prof: Dict[str, Any] = {
            "column": h,
            "python_types_observed": dict(py_types),
            "n_rows": n_rows,
            "n_valid": n_valid,
            "n_missing": missing_count,
            "n_sql_null": n_null_py,
            "missing_rate": round(missing_count / n_rows, 6) if n_rows > 0 else 0.0,
            "all_null": n_rows > 0 and n_valid == 0,
            "high_missingness_gt_20pct": (n_rows > 0 and (missing_count / n_rows) > 0.20),
            "distinct_valid_count": distinct_vals,
            "inferred_role": (
                "all_null" if n_valid == 0 else
                ("numeric_continuous_or_discrete" if is_numeric_like else
                 ("categorical_low_cardinality" if distinct_vals <= 20 else "string_or_identifier"))
            ),
            "sample_values": list(dict.fromkeys(non_missing_strs))[:8],
        }
        if is_numeric_like and numeric_vals:
            s_nums = sorted(numeric_vals)
            mean_v = sum(s_nums) / len(s_nums)
            var_v = sum((x - mean_v) ** 2 for x in s_nums) / (len(s_nums) - 1) if len(s_nums) > 1 else 0.0
            q1 = percentile_linear(s_nums, 0.25)
            med = percentile_linear(s_nums, 0.50)
            q3 = percentile_linear(s_nums, 0.75)
            iqr = q3 - q1
            lo_fence = q1 - 1.5 * iqr
            hi_fence = q3 + 1.5 * iqr
            iqr_outliers = sum(1 for x in s_nums if x < lo_fence or x > hi_fence) if iqr > 0 else 0
            prof["numeric_summary"] = {
                "n_numeric": len(s_nums),
                "n_non_numeric_in_numeric_col": sum(non_numeric_tokens.values()),
                "non_numeric_samples": dict(non_numeric_tokens.most_common(5)),
                "min": s_nums[0],
                "q1": q1,
                "median": med,
                "q3": q3,
                "max": s_nums[-1],
                "mean": round(mean_v, 6),
                "sd": round(math.sqrt(var_v), 6),
                "zero_variance": var_v == 0.0,
                "iqr_outlier_count": iqr_outliers,
                "exact_zero_count": sum(1 for x in s_nums if x == 0.0),
            }
        elif distinct_vals <= 20 and n_valid > 0:
            prof["category_counts"] = dict(Counter(non_missing_strs).most_common(20))

        col_profiles.append(prof)

    return {
        "row_count": n_rows,
        "column_count": len(headers),
        "headers": headers,
        "exact_duplicate_groups": dup_groups,
        "exact_duplicate_extra_rows": dup_extra_rows,
        "columns": col_profiles,
    }


def inspect_sqlite_readonly(db_path: Path) -> Dict[str, Any]:
    """Inspect a SQLite database safely in read-only mode."""
    result: Dict[str, Any] = {"format": "sqlite", "db_path": str(db_path), "tables": {}, "views": [], "errors": []}
    try:
        uri = f"file:{db_path.resolve().as_posix()}?mode=ro"
        conn = sqlite3.connect(uri, uri=True, timeout=5.0)
    except sqlite3.Error as exc:
        result["errors"].append(f"sqlite_connect_failed:{exc}")
        return result

    try:
        cur = conn.cursor()
        cur.execute("SELECT type, name, sql FROM sqlite_master WHERE type IN ('table', 'view') AND name NOT LIKE 'sqlite_%' ORDER BY type, name")
        objs = cur.fetchall()
        for obj_type, name, ddl in objs:
            if obj_type == "view":
                result["views"].append({"name": name, "sql": ddl})
            safe_name = name.replace('"', '""')
            cur.execute(f'PRAGMA table_info("{safe_name}")')
            pragma_cols = [
                {
                    "cid": r[0], "name": r[1], "declared_type": r[2],
                    "notnull": bool(r[3]), "default_value": r[4], "pk_index": r[5],
                }
                for r in cur.fetchall()
            ]
            cur.execute(f'PRAGMA foreign_key_list("{safe_name}")')
            fks = [
                {"id": r[0], "table": r[2], "from": r[3], "to": r[4]}
                for r in cur.fetchall()
            ]
            cur.execute(f'SELECT COUNT(*) FROM "{safe_name}"')
            total_rows = int(cur.fetchone()[0])

            # Fetch up to 20,000 rows for full profiling (safe & fast for scientific datasets)
            limit = 20000
            cur.execute(f'SELECT * FROM "{safe_name}" LIMIT {limit}')
            col_names = [d[0] for d in cur.description or []]
            fetched = cur.fetchall()
            dict_rows = [{col_names[i]: row[i] for i in range(len(col_names))} for row in fetched]
            profile = profile_rows(col_names, dict_rows)
            profile["truncated_for_profile"] = total_rows > limit
            profile["exact_total_rows"] = total_rows

            # Detect mixed SQLite storage classes (e.g., TEXT inside REAL/INTEGER column)
            mixed_type_warnings = []
            for pc in pragma_cols:
                cname = pc["name"]
                decl = (pc["declared_type"] or "").upper()
                cprof = next((c for c in profile["columns"] if c["column"] == cname), None)
                if cprof and any(k in decl for k in ("INT", "REAL", "FLOAT", "DOUBLE", "NUM")):
                    if "str" in cprof["python_types_observed"]:
                        mixed_type_warnings.append(
                            f"Column '{cname}' declared as {decl} contains SQLite TEXT values ({cprof['python_types_observed']})"
                        )

            result["tables"][name] = {
                "object_type": obj_type,
                "ddl": ddl,
                "pragma_columns": pragma_cols,
                "foreign_keys": fks,
                "mixed_type_warnings": mixed_type_warnings,
                "profile": profile,
            }
    except sqlite3.Error as exc:
        result["errors"].append(f"sqlite_query_failed:{exc}")
    finally:
        conn.close()

    return result


def inspect_delimited_file(path: Path) -> Dict[str, Any]:
    raw = path.read_bytes()
    if len(raw) == 0:
        return {"format": "delimited", "empty_file": True, "row_count": 0, "columns": []}
    encoding = "utf-8"
    for enc in ("utf-8-sig", "utf-8", "gb18030", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
            encoding = enc
            break
        except UnicodeDecodeError:
            continue
    else:
        text = raw.decode("utf-8", errors="replace")
        encoding = "utf-8-replace"

    ext = path.suffix.lower()
    first_non_empty = next((ln for ln in text.splitlines() if ln.strip()), "")
    if ext in (".tsv", ".tab"):
        delim = "\t"
    else:
        counts = {d: first_non_empty.count(d) for d in (",", "\t", ";", "|")}
        delim = max(counts, key=counts.get) if max(counts.values()) > 0 else ","

    reader = csv.DictReader(io.StringIO(text.replace("\x00", "")), delimiter=delim)
    headers = list(reader.fieldnames or [])
    rows = [dict(r) for r in reader if any((v or "").strip() for v in r.values())]
    prof = profile_rows(headers, rows)
    return {"format": "delimited", "encoding": encoding, "delimiter": "\\t" if delim == "\t" else delim, "profile": prof}


def classify_file(rel: str) -> str:
    low = rel.lower()
    name = Path(low).name
    ext = Path(low).suffix
    if name == "case.json":
        return "case_metadata"
    if name == "task.md":
        return "task_prompt"
    if ext in (".db", ".sqlite", ".sqlite3"):
        return "sqlite_database"
    if any(k in low for k in ("dict", "schema", "meta", "unit", "spec", "contract")):
        return "dictionary_or_metadata"
    if ext in (".csv", ".tsv", ".tab", ".jsonl", ".ndjson"):
        return "tabular_data"
    if ext == ".pdf":
        return "pdf_source"
    if ext in (".json", ".yaml", ".yml", ".md", ".txt", ".sql"):
        return "text_or_config"
    return "other"


def inspect_inputs(input_dir: Path, work_dir: Path, case_json_path: Optional[Path], snapshot: bool) -> Dict[str, Any]:
    work_dir.mkdir(parents=True, exist_ok=True)
    snap_dir = work_dir / "raw_snapshot"
    if snapshot:
        snap_dir.mkdir(parents=True, exist_ok=True)

    report: Dict[str, Any] = {
        "engine_version": ENGINE_VERSION,
        "inspected_at_utc": datetime.now(timezone.utc).isoformat(),
        "input_dir": str(input_dir),
        "work_dir": str(work_dir),
        "case_summary": {},
        "files": [],
        "tabular_profiles": {},
        "sqlite_profiles": {},
        "errors": [],
    }

    if not input_dir.exists():
        report["errors"].append(f"input_dir_not_found:{input_dir}")
        return report

    cj = case_json_path if case_json_path else (input_dir / "case.json")
    if cj.exists():
        try:
            case_obj = json.loads(cj.read_text(encoding="utf-8-sig"))
            report["case_summary"] = {
                "case_json_path": str(cj),
                "case_id": case_obj.get("case_id") or case_obj.get("id"),
                "top_level_keys": list(case_obj.keys()),
                "output_contract": case_obj.get("output_contract"),
            }
        except Exception as exc:
            report["errors"].append(f"case_json_parse_error:{exc}")

    for path in sorted(input_dir.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(input_dir).as_posix()
        role = classify_file(rel)
        entry: Dict[str, Any] = {"relative_path": rel, "absolute_path": str(path), "role": role, "extension": path.suffix.lower()}
        try:
            entry["size_bytes"] = path.stat().st_size
            entry["sha256"] = sha256_file(path)
            if snapshot:
                dest = snap_dir / rel
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(path, dest)
                entry["snapshot_path"] = str(dest)
        except OSError as exc:
            entry["error"] = str(exc)
            report["errors"].append(f"read_error:{rel}:{exc}")
            report["files"].append(entry)
            continue

        ext = path.suffix.lower()
        if ext in (".db", ".sqlite", ".sqlite3"):
            sq = inspect_sqlite_readonly(path)
            report["sqlite_profiles"][rel] = sq
            if sq["errors"]:
                report["errors"].extend(sq["errors"])
        elif ext in (".csv", ".tsv", ".tab"):
            try:
                report["tabular_profiles"][rel] = inspect_delimited_file(path)
            except Exception as exc:
                report["errors"].append(f"tabular_inspect_error:{rel}:{exc}")
        elif ext in (".json", ".jsonl", ".ndjson") and role != "case_metadata":
            try:
                txt = path.read_text(encoding="utf-8-sig")
                if ext == ".json":
                    obj = json.loads(txt)
                    if isinstance(obj, list) and obj and isinstance(obj[0], dict):
                        headers = list(dict.fromkeys(k for r in obj for k in r.keys()))
                        report["tabular_profiles"][rel] = {"format": "json_array", "profile": profile_rows(headers, obj)}
                    elif isinstance(obj, dict):
                        entry["json_top_keys"] = list(obj.keys())[:30]
                else:
                    recs = [json.loads(ln) for ln in txt.splitlines() if ln.strip()]
                    headers = list(dict.fromkeys(k for r in recs if isinstance(r, dict) for k in r.keys()))
                    report["tabular_profiles"][rel] = {"format": "jsonl", "profile": profile_rows(headers, recs)}
            except Exception as exc:
                entry["json_parse_error"] = str(exc)

        report["files"].append(entry)

    out_path = work_dir / "inspection_report.json"
    out_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description="Forensic inspector for statistical analysis & SQLite inputs.")
    parser.add_argument("--input-dir", type=Path, default=Path("/input"), help="Read-only input directory.")
    parser.add_argument("--work-dir", type=Path, default=Path("/app/work"), help="Work directory.")
    parser.add_argument("--case-json", type=Path, default=None, help="Optional explicit path to case.json.")
    parser.add_argument("--no-snapshot", action="store_true", help="Skip raw snapshot copy.")
    args = parser.parse_args()

    rep = inspect_inputs(args.input_dir, args.work_dir, args.case_json, snapshot=not args.no_snapshot)
    summary = {
        "case_id": rep["case_summary"].get("case_id"),
        "output_contract_present": rep["case_summary"].get("output_contract") is not None,
        "file_count": len(rep["files"]),
        "tabular_files": list(rep["tabular_profiles"].keys()),
        "sqlite_databases": {
            k: list(v.get("tables", {}).keys()) for k, v in rep["sqlite_profiles"].items()
        },
        "errors": rep["errors"],
        "inspection_report_path": str(args.work_dir / "inspection_report.json"),
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0 if not rep["errors"] else 1


if __name__ == "__main__":
    sys.exit(main())
