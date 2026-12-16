#!/usr/bin/env python3
"""Offline Statistical Verification, Cross-Backend & Edge-Case Regression Suite.

Tests:
  1. End-to-end synthetic SQLite DB workflow (inspect -> stats_engine -> verify_stats 9/9)
  2. Cross-backend numerical equivalence (scipy+numpy vs pure-Python stdlib, when scipy available)
  3. Design cardinality guard (3 groups refused by 2-group test), heteroscedastic Welch routing,
     and sparse 2x2 Fisher exact routing
  4. Reliability edge cases: n=1 insufficient sample, zero-variance group (SD=0),
     high missingness (>20%) + all-null + unspecified unit, broken/missing SQLite DB
  5. Output contract validation (S8) and tamper + overclaim detection (S6, S7)

NOTE: All datasets in this suite are synthetic self-tests for engineering
verification and do NOT represent formal benchmark test cases or scores.
"""

from __future__ import annotations

import json
import sqlite3
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
SKILL_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from inspect_stats_input import inspect_inputs  # noqa: E402
from stats_engine import HAS_SCIPY, fisher_exact_2x2, run_analysis  # noqa: E402
from verify_stats import verify_stats_all  # noqa: E402


def assert_eq(a: Any, b: Any, msg: str) -> None:
    if a != b:
        raise AssertionError(f"{msg}: expected {b!r}, got {a!r}")


def assert_close(a: float, b: float, tol: float, msg: str) -> None:
    if abs(a - b) > tol:
        raise AssertionError(f"{msg}: |{a} - {b}| = {abs(a - b)} > {tol}")


def test_1_sqlite_end_to_end(tmp: Path) -> Dict[str, Any]:
    ex_dir = SKILL_ROOT / "examples" / "synthetic_sqlite_case"
    sys.path.insert(0, str(ex_dir))
    from build_synthetic_db import build_db  # type: ignore

    in_dir = tmp / "t1_in"
    in_dir.mkdir(parents=True)
    db_path = in_dir / "synthetic_demo.db"
    build_db(ex_dir / "synthetic_sample.csv", db_path)

    work = tmp / "t1_work"
    out = tmp / "t1_out"

    insp = inspect_inputs(in_dir, work, None, snapshot=True)
    assert_eq(insp["errors"], [], "SQLite inspection errors")
    sq_tbl = insp["sqlite_profiles"]["synthetic_demo.db"]["tables"]["measurements"]
    assert_eq(sq_tbl["profile"]["exact_total_rows"], 37, "SQLite row count")
    assert_eq(sq_tbl["profile"]["exact_duplicate_extra_rows"], 1, "SQLite exact duplicate detected")
    assert len(sq_tbl["mixed_type_warnings"]) == 1, "SQLite TEXT-in-REAL warning detected"

    # Build spec pointing directly at the read-only SQLite DB
    spec = json.loads((ex_dir / "analysis_spec.json").read_text(encoding="utf-8"))
    spec["source"] = {
        "type": "sqlite",
        "db_path": str(db_path),
        "query": "SELECT * FROM measurements",
        "numeric_columns": ["baseline_score", "post_score", "dose_mg_l", "biomarker_y"],
        "categorical_columns": ["sample_id", "group_arm", "responder"],
    }
    spec_p = work / "spec_sqlite.json"
    spec_p.write_text(json.dumps(spec, indent=2), encoding="utf-8")

    run_analysis(spec_p, out, work, force_stdlib=False)
    ver = verify_stats_all(out, work, None, require_result_json=False)
    assert_eq(ver["overall_status"], "PASS", f"SQLite verify failed: {ver}")
    assert_eq(ver["passed_count"], 9, "All 9 invariants must pass")

    res = json.loads((out / "statistical_results.json").read_text(encoding="utf-8"))
    # Verify outlier & duplicate sensitivity recorded on 3-group test
    mg = next(a for a in res["analyses"] if a["id"] == "multi_arm_biomarker")
    assert mg["sensitivity"]["iqr_outliers"]["outliers_removed"] >= 1, "IQR outlier sensitivity detected"
    assert mg["sensitivity"]["exact_duplicates"]["duplicates_removed"] == 1, "Exact duplicate sensitivity detected"
    assert mg["pairwise_posthoc"]["n_comparisons"] == 3, "3 pairwise post-hoc pairs"

    # Cross-backend equivalence check if SciPy is installed
    cross_checked = False
    if HAS_SCIPY:
        out_std = tmp / "t1_out_stdlib"
        work_std = tmp / "t1_work_stdlib"
        run_analysis(spec_p, out_std, work_std, force_stdlib=True)
        res_std = json.loads((out_std / "statistical_results.json").read_text(encoding="utf-8"))
        mg_s = next(a for a in res_std["analyses"] if a["id"] == "multi_arm_biomarker")
        assert_close(mg["all_omnibus_tests"]["one_way_anova"]["p_value"], mg_s["all_omnibus_tests"]["one_way_anova"]["p_value"], 1e-4, "ANOVA p match")
        assert_close(mg["all_omnibus_tests"]["kruskal_wallis"]["statistic_h"], mg_s["all_omnibus_tests"]["kruskal_wallis"]["statistic_h"], 1e-4, "KW H match")
        assert_close(mg["assumptions"]["variance_homogeneity"]["statistic"], mg_s["assumptions"]["variance_homogeneity"]["statistic"], 1e-4, "Levene F match")
        ols_sp = next(a for a in res["analyses"] if a["id"] == "ols_biomarker")
        ols_st = next(a for a in res_std["analyses"] if a["id"] == "ols_biomarker")
        assert_close(ols_sp["coefficients"][1]["se_hc3"], ols_st["coefficients"][1]["se_hc3"], 1e-4, "OLS HC3 match")
        assert_close(fisher_exact_2x2(1, 9, 8, 2, use_scipy=True), fisher_exact_2x2(1, 9, 8, 2, use_scipy=False), 1e-6, "Fisher exact match")
        cross_checked = True

    return {"test": "sqlite_end_to_end", "status": "PASS", "backend": res["math_backend"], "cross_backend_verified": cross_checked}


def test_2_design_guard_and_routing(tmp: Path) -> Dict[str, Any]:
    work = tmp / "t2_work"
    out = tmp / "t2_out"
    work.mkdir(parents=True)
    csv_p = work / "routing.csv"
    # 2 heteroscedastic groups A (small var) vs B (large var) + sparse 2x2 table + 3-group guard
    rows = ["grp3,grp2,val,treat,resp"]
    a_vals = [10.0, 10.2, 9.8, 10.1, 9.9, 10.05, 9.95, 10.15, 9.85, 10.0]
    b_vals = [15.0, 22.0, 11.0, 25.0, 18.0, 9.0, 27.0, 14.0, 21.0, 16.0]
    for i, v in enumerate(a_vals):
        rows.append(f"G1,A,{v},Drug,{'Yes' if i < 8 else 'No'}")
    for i, v in enumerate(b_vals):
        g3 = "G2" if i < 5 else "G3"
        rows.append(f"{g3},B,{v},Placebo,{'Yes' if i < 1 else 'No'}")
    csv_p.write_text("\n".join(rows) + "\n", encoding="utf-8")

    spec = {
        "seed": 42,
        "bootstrap_resamples": 300,
        "source": {"type": "csv", "path": str(csv_p), "numeric_columns": ["val"], "categorical_columns": ["grp3", "grp2", "treat", "resp"]},
        "units": {"val": "mg/L"},
        "analyses": [
            {"id": "bad_3grp_in_2grp", "type": "two_group_independent", "outcome": "val", "group_col": "grp3"},
            {"id": "het_2grp", "type": "two_group_independent", "outcome": "val", "group_col": "grp2", "groups": ["A", "B"]},
            {"id": "sparse_2x2", "type": "contingency_table", "row_col": "treat", "col_col": "resp"},
        ],
    }
    sp = work / "spec.json"
    sp.write_text(json.dumps(spec), encoding="utf-8")
    run_analysis(sp, out, work)
    res = json.loads((out / "statistical_results.json").read_text(encoding="utf-8"))

    a_bad = next(a for a in res["analyses"] if a["id"] == "bad_3grp_in_2grp")
    assert_eq(a_bad["status"], "blocked_design_mismatch", "3 groups blocked from 2-group t-test")

    a_het = next(a for a in res["analyses"] if a["id"] == "het_2grp")
    assert_eq(a_het["primary_method"], "welch_t", "heteroscedastic normal 2-group routes to Welch t")

    a_2x2 = next(a for a in res["analyses"] if a["id"] == "sparse_2x2")
    assert_eq(a_2x2["primary_method"], "fisher_exact_2x2", "sparse 2x2 routes to Fisher exact")
    assert a_2x2["effect_sizes"]["odds_ratio"] is not None, "OR computed"

    ver = verify_stats_all(out, work, None, False)
    assert_eq(ver["overall_status"], "PASS", f"routing verify failed: {ver}")
    return {"test": "design_guard_and_routing", "status": "PASS"}


def test_3_reliability_edge_cases(tmp: Path) -> Dict[str, Any]:
    work = tmp / "t3_work"
    out = tmp / "t3_out"
    work.mkdir(parents=True)
    csv_p = work / "edge.csv"
    csv_p.write_text(
        "grp,const_y,tiny_y,mostly_missing,all_null\n"
        "A,5.0,1.0,10.0,NA\n"
        "A,5.0,NA,NA,NA\n"
        "A,5.0,NA,NA,NA\n"
        "B,8.0,2.0,NA,NA\n"
        "B,8.0,NA,NA,NA\n"
        "B,8.0,NA,20.0,NA\n",
        encoding="utf-8",
    )
    spec = {
        "seed": 42,
        "bootstrap_resamples": 200,
        "source": {"type": "csv", "path": str(csv_p), "numeric_columns": ["const_y", "tiny_y", "mostly_missing", "all_null"], "categorical_columns": ["grp"]},
        "units": {},
        "analyses": [
            {"id": "zero_var_test", "type": "two_group_independent", "outcome": "const_y", "group_col": "grp"},
            {"id": "tiny_n_test", "type": "two_group_independent", "outcome": "tiny_y", "group_col": "grp"},
        ],
    }
    sp = work / "spec.json"
    sp.write_text(json.dumps(spec), encoding="utf-8")
    run_analysis(sp, out, work)
    res = json.loads((out / "statistical_results.json").read_text(encoding="utf-8"))
    exc_types = {e["exception_type"] for e in res["exceptions"]}
    assert "zero_variance_group" in exc_types, "zero variance exception"
    assert "insufficient_sample_size" in exc_types, "insufficient n exception"
    assert "high_missingness_warning" in exc_types, "high missingness warning"
    assert "unit_unspecified" in exc_types, "unspecified unit warning"
    ver = verify_stats_all(out, work, None, False)
    assert_eq(ver["overall_status"], "PASS", f"edge cases verify failed: {ver}")

    # Broken/corrupt SQLite DB test
    bad_db = work / "corrupt.db"
    bad_db.write_text("NOT A VALID SQLITE DATABASE FILE", encoding="utf-8")
    bad_spec = {"source": {"type": "sqlite", "db_path": str(bad_db), "query": "SELECT 1"}, "analyses": []}
    bsp = work / "bad_sql.json"
    bsp.write_text(json.dumps(bad_spec), encoding="utf-8")
    err_res = run_analysis(bsp, out / "bad_sql", work / "bad_sql_w")
    assert_eq(err_res["status"], "blocked_source_error", "corrupt SQLite handled cleanly")
    return {"test": "reliability_edge_cases", "status": "PASS"}


def test_4_contract_and_tamper_overclaim(tmp: Path) -> Dict[str, Any]:
    ex_dir = SKILL_ROOT / "examples" / "synthetic_sqlite_case"
    work = tmp / "t4_work"
    out = tmp / "t4_out"
    work.mkdir(parents=True)
    spec = json.loads((ex_dir / "analysis_spec.json").read_text(encoding="utf-8"))
    spec["source"]["path"] = str(ex_dir / "synthetic_sample.csv")
    sp = work / "spec.json"
    sp.write_text(json.dumps(spec), encoding="utf-8")
    run_analysis(sp, out, work)

    case_json = work / "case.json"
    case_json.write_text(
        json.dumps({"case_id": "synthetic-stats-01", "output_contract": {"required": ["case_id", "status", "statistical_summary"]}}),
        encoding="utf-8",
    )
    (out / "result.json").write_text(
        json.dumps({
            "case_id": "synthetic-stats-01",
            "status": "completed",
            "statistical_summary": str(out / "statistical_results.json"),
            "sources": [str(ex_dir / "synthetic_sample.csv")],
            "uncertainty": ["Observational example; 1 outlier in LowDose."],
            "change_records": str(out / "run_manifest.json"),
        }),
        encoding="utf-8",
    )
    ver_ok = verify_stats_all(out, work, case_json, require_result_json=True)
    assert_eq(ver_ok["overall_status"], "PASS", f"valid contract verify failed: {ver_ok}")

    # Tamper reported mean AND inject forbidden overclaim phrase
    rj = json.loads((out / "statistical_results.json").read_text(encoding="utf-8"))
    rj["overall_descriptive"]["biomarker_y"]["mean"] = 999.999
    (out / "statistical_results.json").write_text(json.dumps(rj, indent=2), encoding="utf-8")
    md_p = out / "statistical_report.md"
    md_p.write_text(md_p.read_text(encoding="utf-8") + "\n结论：p=0.04 证明有效。\n", encoding="utf-8")

    ver_bad = verify_stats_all(out, work, case_json, require_result_json=True)
    assert_eq(ver_bad["overall_status"], "FAIL", "tamper + overclaim must fail")
    assert_eq(ver_bad["checks"]["S6_independent_recomputation"]["status"], "FAIL", "S6 catches mean tamper")
    assert_eq(ver_bad["checks"]["S7_scientific_phrasing_and_guardrails"]["status"], "FAIL", "S7 catches overclaim")
    return {"test": "contract_and_tamper_overclaim", "status": "PASS"}


def main() -> int:
    results: List[Dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="sci_stats_selftest_") as td:
        tmp = Path(td)
        for fn in (
            test_1_sqlite_end_to_end,
            test_2_design_guard_and_routing,
            test_3_reliability_edge_cases,
            test_4_contract_and_tamper_overclaim,
        ):
            results.append(fn(tmp))
    print(json.dumps({"self_test_suite": "ALL_PASSED", "test_count": len(results), "results": results}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
