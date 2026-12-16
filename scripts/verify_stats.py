#!/usr/bin/env python3
"""Independent 9-Invariant Statistical Audit & Consistency Verifier.

Reloads final saved artifacts from disk and independently verifies:
  S1. Sample-size & duplicate accounting balance (residual == 0)
  S2. Pre-test statistical assumptions & design cardinality compliance
  S3. Effect-size & 95% confidence interval binding on every inferential test
  S4. Multiple-comparison adjustment validity (p_adj >= p_raw, bounds [0,1])
  S5. Mathematical & CI-to-p coherence (q1<=med<=q3, sd>=0, CI bounds, CI vs p)
  S6. Independent recomputation spot-check of descriptive stats from analyzed CSV
  S7. Scientific phrasing & anti-overclaim audit (no unhedged 'proves' / '证明有效', CI guardrail present)
  S8. result.json vs case.json output_contract & artifact existence
  S9. statistical_report.md numeric parity with statistical_results.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from stats_engine import percentile_linear, sample_mean, sample_sd  # noqa: E402

OVERCLAIM_PATTERNS = [
    re.compile(r"证明(?:完全)?有效"),
    re.compile(r"绝对证明"),
    re.compile(r"\bproves?\s+(?:causation|efficacy|effectiveness|the\s+hypothesis)\b", re.IGNORECASE),
    re.compile(r"95%\s*of\s+individual\s+(?:observations|samples|patients)", re.IGNORECASE),
]


def check_contract_keys(res_obj: Dict[str, Any], output_contract: Any) -> List[str]:
    missing: List[str] = []
    if isinstance(output_contract, list):
        for k in output_contract:
            if isinstance(k, str) and k not in res_obj:
                missing.append(k)
    elif isinstance(output_contract, dict):
        if isinstance(output_contract.get("required"), list):
            for k in output_contract["required"]:
                if isinstance(k, str) and k not in res_obj:
                    missing.append(k)
        elif isinstance(output_contract.get("fields"), dict):
            for k in output_contract["fields"].keys():
                if k not in res_obj:
                    missing.append(k)
        elif isinstance(output_contract.get("fields"), list):
            for item in output_contract["fields"]:
                if isinstance(item, str) and item not in res_obj:
                    missing.append(item)
                elif isinstance(item, dict) and item.get("name") and item["name"] not in res_obj:
                    missing.append(item["name"])
        else:
            meta = {"schema_version", "description", "notes", "format", "type"}
            for k in output_contract.keys():
                if k not in meta and k not in res_obj:
                    missing.append(k)
    return missing


def verify_stats_all(
    output_dir: Path,
    work_dir: Path,
    case_json_path: Optional[Path],
    require_result_json: bool,
) -> Dict[str, Any]:
    checks: Dict[str, Dict[str, Any]] = {}
    res_path = output_dir / "statistical_results.json"
    md_path = output_dir / "statistical_report.md"
    man_path = output_dir / "run_manifest.json"
    csv_path = work_dir / "analyzed_dataset.csv"

    if not res_path.exists() or not man_path.exists():
        return {
            "verified_at_utc": datetime.now(timezone.utc).isoformat(),
            "overall_status": "FAIL",
            "fatal_error": f"Missing statistical_results.json or run_manifest.json in {output_dir}",
            "checks": checks,
        }

    res = json.loads(res_path.read_text(encoding="utf-8"))
    man = json.loads(man_path.read_text(encoding="utf-8"))

    # S1: Sample-size accounting
    s1_issues: List[str] = []
    acct = res.get("sample_accounting", {})
    csv_rows: List[Dict[str, str]] = []
    if csv_path.exists():
        with csv_path.open("r", encoding="utf-8", newline="") as f:
            csv_rows = list(csv.DictReader(f))
        if len(csv_rows) != int(acct.get("n_analyzed_rows", -1)):
            s1_issues.append(f"analyzed_dataset.csv rows ({len(csv_rows)}) != n_analyzed_rows ({acct.get('n_analyzed_rows')})")
    else:
        s1_issues.append(f"analyzed_dataset.csv missing at {csv_path}")
    if int(acct.get("balance_residual", -1)) != 0:
        s1_issues.append(f"sample_accounting balance_residual != 0 ({acct.get('balance_residual')})")
    checks["S1_sample_accounting"] = {"status": "PASS" if not s1_issues else "FAIL", "issues": s1_issues}

    analyses = res.get("analyses", [])
    inferential_types = {"two_group_independent", "two_group_paired", "multi_group_independent", "correlation", "ols_regression", "contingency_table"}

    # S2: Assumptions & design cardinality
    s2_issues: List[str] = []
    for a in analyses:
        if a.get("type") not in inferential_types or a.get("status") != "completed":
            continue
        if a["type"] == "correlation":
            for item in a.get("results", []):
                if item.get("status") == "completed" and "assumptions" not in item:
                    s2_issues.append(f"correlation {item.get('predictor')} missing assumptions")
        elif "assumptions" not in a:
            s2_issues.append(f"analysis '{a.get('id')}' missing pre-test 'assumptions'")
        if a["type"] == "two_group_independent" and len(a.get("groups", [])) != 2:
            s2_issues.append(f"two_group_independent '{a.get('id')}' has {len(a.get('groups', []))} groups (must be 2)")
    checks["S2_assumptions_and_design"] = {"status": "PASS" if not s2_issues else "FAIL", "issues": s2_issues}

    # S3: Effect sizes & CIs bound to every completed inferential test
    s3_issues: List[str] = []
    for a in analyses:
        if a.get("type") not in inferential_types or a.get("status") != "completed":
            continue
        aid = a.get("id")
        if a["type"] in ("two_group_independent", "two_group_paired", "multi_group_independent", "contingency_table"):
            if not a.get("effect_sizes"):
                s3_issues.append(f"analysis '{aid}' missing effect_sizes")
        elif a["type"] == "correlation":
            for item in a.get("results", []):
                if item.get("status") == "completed" and item.get("pearson_r") is None and item.get("spearman_rho") is None:
                    s3_issues.append(f"correlation '{aid}' predictor '{item.get('predictor')}' missing effect size")
        elif a["type"] == "ols_regression":
            if (a.get("model_fit") or {}).get("r_squared") is None:
                s3_issues.append(f"ols '{aid}' missing r_squared")
            for c in a.get("coefficients", []):
                if c.get("ci95_classical") is None or c.get("ci95_hc3") is None:
                    s3_issues.append(f"ols '{aid}' term '{c.get('term')}' missing classical/HC3 95% CI")
    checks["S3_effect_size_and_ci_binding"] = {"status": "PASS" if not s3_issues else "FAIL", "issues": s3_issues}

    # S4: Multiple-comparison adjustment validity
    s4_issues: List[str] = []
    for a in analyses:
        if a.get("status") != "completed":
            continue
        if a.get("type") == "multi_group_independent":
            ph = a.get("pairwise_posthoc") or {}
            pairs = ph.get("pairs") or []
            if len(pairs) > 1:
                for pr in pairs:
                    p_r, p_h, p_b = pr.get("p_raw"), pr.get("p_holm"), pr.get("p_bh_fdr")
                    if p_h is None or p_b is None:
                        s4_issues.append(f"'{a['id']}' pair '{pr.get('pair')}' missing p_holm or p_bh_fdr")
                    elif p_r is not None:
                        if p_h + 1e-6 < p_r or p_b + 1e-6 < p_r:
                            s4_issues.append(f"'{a['id']}' pair '{pr.get('pair')}' adjusted p < raw p ({p_h}, {p_b} vs {p_r})")
                        if not (0.0 <= p_h <= 1.0 and 0.0 <= p_b <= 1.0):
                            s4_issues.append(f"'{a['id']}' pair '{pr.get('pair')}' adjusted p out of [0,1]")
        elif a.get("type") == "correlation":
            items = a.get("results") or []
            if len(items) > 1:
                for it in items:
                    p_r, p_h, p_b = it.get("p_raw"), it.get("p_holm"), it.get("p_bh_fdr")
                    if p_h is None or p_b is None:
                        s4_issues.append(f"correlation '{a['id']}' predictor '{it.get('predictor')}' missing p_holm/p_bh_fdr")
                    elif p_r is not None and (p_h + 1e-6 < p_r or p_b + 1e-6 < p_r):
                        s4_issues.append(f"correlation '{a['id']}' adjusted p < raw p")
    checks["S4_multiple_comparison_adjustment"] = {"status": "PASS" if not s4_issues else "FAIL", "issues": s4_issues}

    # S5: Mathematical & CI-to-p coherence
    s5_issues: List[str] = []
    for col, d in (res.get("overall_descriptive") or {}).items():
        if d.get("all_null"):
            continue
        if d.get("sd") is not None and d["sd"] < 0:
            s5_issues.append(f"descriptive '{col}' negative sd={d['sd']}")
        if d.get("q1") is not None and d.get("median") is not None and d.get("q3") is not None:
            if not (d["min"] - 1e-9 <= d["q1"] <= d["median"] <= d["q3"] <= d["max"] + 1e-9):
                s5_issues.append(f"descriptive '{col}' quantile ordering violated")
        ci = d.get("ci95_mean")
        if ci and ci[0] is not None and ci[1] is not None:
            if not (ci[0] - 1e-6 <= d["mean"] <= ci[1] + 1e-6):
                s5_issues.append(f"descriptive '{col}' mean outside 95% CI")

    for a in analyses:
        if a.get("status") != "completed":
            continue
        if a["type"] == "two_group_independent":
            wt = (a.get("all_tests") or {}).get("welch_t") or {}
            ci = wt.get("ci95_mean_diff")
            p_w = wt.get("p_value")
            if ci and p_w is not None and ci[0] is not None and ci[1] is not None:
                if ci[0] > ci[1] + 1e-6:
                    s5_issues.append(f"'{a['id']}' Welch CI inverted: {ci}")
                # Check CI-vs-p coherence away from boundary
                excludes_zero = (ci[0] > 1e-5) or (ci[1] < -1e-5)
                if excludes_zero and p_w > 0.051:
                    s5_issues.append(f"'{a['id']}' Welch 95% CI excludes 0 ({ci}) yet p={p_w} > 0.05")
                if (ci[0] < -1e-5 and ci[1] > 1e-5) and p_w < 0.049:
                    s5_issues.append(f"'{a['id']}' Welch 95% CI includes 0 ({ci}) yet p={p_w} < 0.05")
        elif a["type"] == "ols_regression":
            for c in a.get("coefficients", []):
                ci = c.get("ci95_classical")
                p_c = c.get("p_classical")
                if ci and p_c is not None and ci[0] is not None and ci[1] is not None:
                    if not (ci[0] - 1e-5 <= c["estimate"] <= ci[1] + 1e-5):
                        s5_issues.append(f"ols '{a['id']}' term '{c['term']}' estimate outside CI")
    checks["S5_mathematical_and_ci_coherence"] = {"status": "PASS" if not s5_issues else "FAIL", "issues": s5_issues}

    # S6: Independent recomputation spot-check from analyzed_dataset.csv
    s6_issues: List[str] = []
    cols_recomputed = 0
    if csv_rows:
        for col, d in (res.get("overall_descriptive") or {}).items():
            if d.get("all_null"):
                continue
            vals = []
            for r in csv_rows:
                raw_s = r.get(col, "")
                if raw_s != "":
                    try:
                        vals.append(float(raw_s))
                    except ValueError:
                        pass
            cols_recomputed += 1
            if len(vals) != int(d["n_valid"]):
                s6_issues.append(f"recompute '{col}' n_valid mismatch: csv={len(vals)}, report={d['n_valid']}")
                continue
            m_re = sample_mean(vals)
            if abs(m_re - float(d["mean"])) > 1e-4:
                s6_issues.append(f"recompute '{col}' mean drift: csv={m_re:.6f}, report={d['mean']}")
            if len(vals) >= 2 and d.get("sd") is not None:
                sd_re = sample_sd(vals)
                if abs(sd_re - float(d["sd"])) > 1e-4:
                    s6_issues.append(f"recompute '{col}' sd drift: csv={sd_re:.6f}, report={d['sd']}")
            med_re = percentile_linear(sorted(vals), 0.50)
            if abs(med_re - float(d["median"])) > 1e-4:
                s6_issues.append(f"recompute '{col}' median drift: csv={med_re:.6f}, report={d['median']}")
    checks["S6_independent_recomputation"] = {
        "status": "PASS" if not s6_issues else "FAIL",
        "columns_recomputed": cols_recomputed,
        "issues": s6_issues,
    }

    # S7: Scientific phrasing & anti-overclaim check
    s7_issues: List[str] = []
    if not md_path.exists():
        s7_issues.append("statistical_report.md missing")
    else:
        md_txt = md_path.read_text(encoding="utf-8")
        for pat in OVERCLAIM_PATTERNS:
            if pat.search(md_txt):
                s7_issues.append(f"Overclaiming phrase matched in report: {pat.pattern}")
        if "NOT the range of individual observations" not in md_txt and "个体取值范围" not in md_txt:
            s7_issues.append("Report missing explicit CI-interpretation guardrail (not individual range).")
    checks["S7_scientific_phrasing_and_guardrails"] = {"status": "PASS" if not s7_issues else "FAIL", "issues": s7_issues}

    # S8: Output contract & artifact existence
    s8_issues: List[str] = []
    rj_path = output_dir / "result.json"
    if rj_path.exists():
        try:
            rj = json.loads(rj_path.read_text(encoding="utf-8"))
            if not rj.get("case_id"):
                s8_issues.append("result.json missing non-empty case_id")
            for k in ("status", "sources", "uncertainty", "change_records"):
                if k not in rj:
                    s8_issues.append(f"result.json missing provenance field '{k}'")
            if case_json_path and case_json_path.exists():
                cj = json.loads(case_json_path.read_text(encoding="utf-8-sig"))
                exp_cid = cj.get("case_id") or cj.get("id")
                if exp_cid and rj.get("case_id") != exp_cid:
                    s8_issues.append(f"case_id mismatch: {rj.get('case_id')} vs {exp_cid}")
                if cj.get("output_contract") is not None:
                    for mk in check_contract_keys(rj, cj["output_contract"]):
                        s8_issues.append(f"result.json missing output_contract field '{mk}'")
        except Exception as exc:
            s8_issues.append(f"result.json parse error: {exc}")
    elif require_result_json:
        s8_issues.append(f"result.json missing at {rj_path}")

    for k, p_str in (man.get("outputs") or {}).items():
        if k.endswith("_sha256"):
            continue
        if not Path(p_str).exists():
            s8_issues.append(f"Manifest output '{k}' missing on disk: {p_str}")
    checks["S8_output_contract_and_artifacts"] = {"status": "PASS" if not s8_issues else "FAIL", "issues": s8_issues}

    # S9: Markdown-to-JSON numeric parity
    s9_issues: List[str] = []
    if md_path.exists():
        md_txt = md_path.read_text(encoding="utf-8")
        expected_snips = [
            f"`n_raw={acct.get('n_raw_rows')}`",
            f"`n_analyzed={acct.get('n_analyzed_rows')}`",
            f"**Exceptions Logged**: {res.get('exceptions_count')}",
        ]
        for sn in expected_snips:
            if sn not in md_txt:
                s9_issues.append(f"statistical_report.md missing synchronized figure: {sn}")
    else:
        s9_issues.append("statistical_report.md missing")
    checks["S9_markdown_json_parity"] = {"status": "PASS" if not s9_issues else "FAIL", "issues": s9_issues}

    all_ok = all(c["status"] == "PASS" for c in checks.values())
    ver = {
        "verified_at_utc": datetime.now(timezone.utc).isoformat(),
        "overall_status": "PASS" if all_ok else "FAIL",
        "passed_count": sum(1 for c in checks.values() if c["status"] == "PASS"),
        "total_checks": len(checks),
        "checks": checks,
    }
    (output_dir / "verification_report.json").write_text(json.dumps(ver, ensure_ascii=False, indent=2), encoding="utf-8")
    return ver


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent 9-invariant statistical auditor.")
    parser.add_argument("--output-dir", type=Path, default=Path("/app/output"))
    parser.add_argument("--work-dir", type=Path, default=Path("/app/work"))
    parser.add_argument("--case-json", type=Path, default=None)
    parser.add_argument("--require-result-json", action="store_true")
    parser.add_argument("--strict", action="store_true")
    args = parser.parse_args()

    ver = verify_stats_all(args.output_dir, args.work_dir, args.case_json, args.require_result_json)
    print(json.dumps(ver, ensure_ascii=False, indent=2))
    if args.strict and ver["overall_status"] != "PASS":
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
