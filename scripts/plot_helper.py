#!/usr/bin/env python3
"""Optional Reproducible Diagnostic & Publication-Honest Chart Generator.

Generates high-DPI PNG plots directly from /app/work/analyzed_dataset.csv and
/app/output/statistical_results.json using matplotlib when installed:
  - Group comparisons (2 or k>=3): Boxplot + jittered raw points + mean & 95% CI
    (explicitly avoids bar-only 'dynamite' plots).
  - Correlations / OLS regression: Scatter plot with OLS fitted line + R^2/r/rho.
Exits gracefully with status note if matplotlib is unavailable.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate honest statistical diagnostic PNG charts.")
    parser.add_argument("--work-dir", type=Path, default=Path("/app/work"))
    parser.add_argument("--out-dir", type=Path, default=Path("/app/output/figures"))
    parser.add_argument("--results-json", type=Path, default=Path("/app/output/statistical_results.json"))
    args = parser.parse_args()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # type: ignore
    except ImportError:
        print(json.dumps({"status": "skipped_matplotlib_unavailable", "charts_generated": []}, indent=2))
        return 0

    csv_path = args.work_dir / "analyzed_dataset.csv"
    if not csv_path.exists() or not args.results_json.exists():
        print(json.dumps({"status": "skipped_missing_inputs", "charts_generated": []}, indent=2))
        return 0

    res = json.loads(args.results_json.read_text(encoding="utf-8"))
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    generated: List[str] = []
    rng = random.Random(int(res.get("seed", 42)))

    for a in res.get("analyses", []):
        if a.get("status") != "completed":
            continue
        aid = str(a.get("id", "analysis")).replace(" ", "_")
        atype = a.get("type")

        if atype in ("two_group_independent", "multi_group_independent"):
            outcome = a["outcome"]
            gcol = a["group_col"]
            groups = a["groups"]
            unit = a.get("unit") or ""
            by_g: Dict[str, List[float]] = defaultdict(list)
            for r in rows:
                gv = (r.get(gcol) or "").strip()
                yv = r.get(outcome, "")
                if gv in groups and yv != "":
                    try:
                        by_g[gv].append(float(yv))
                    except ValueError:
                        pass
            data = [by_g[g] for g in groups]
            if not all(data):
                continue

            fig, ax = plt.subplots(figsize=(max(6.0, 1.8 * len(groups)), 4.6), dpi=180)
            ax.boxplot(data, positions=range(1, len(groups) + 1), widths=0.45, showfliers=False)
            for idx, (g, vals) in enumerate(zip(groups, data), start=1):
                xs = [idx + rng.uniform(-0.14, 0.14) for _ in vals]
                ax.scatter(xs, vals, alpha=0.55, s=18, zorder=3)
                d_g = (a.get("descriptive") or {}).get(g) or {}
                m = d_g.get("mean")
                ci = d_g.get("ci95_mean")
                if m is not None and ci and ci[0] is not None and ci[1] is not None:
                    ax.errorbar(idx + 0.25, m, yerr=[[m - ci[0]], [ci[1] - m]], fmt="D", capsize=4, zorder=4)
            ax.set_xticks(range(1, len(groups) + 1))
            ax.set_xticklabels([f"{g}\n(n={len(by_g[g])})" for g in groups])
            ax.set_ylabel(f"{outcome} ({unit})" if unit else outcome)
            p_val = (a.get("primary_test") or {}).get("p_value")
            ax.set_title(f"{outcome} by {gcol} | {a.get('primary_method')} p={p_val} (Box + Raw Points + Mean 95% CI)")
            ax.grid(axis="y", alpha=0.25)
            fig.tight_layout()
            out_png = args.out_dir / f"{aid}_group_comparison.png"
            fig.savefig(out_png)
            plt.close(fig)
            generated.append(str(out_png))

        elif atype == "ols_regression" and len(a.get("predictors", [])) == 1:
            pred = a["predictors"][0]
            outcome = a["outcome"]
            xs, ys = [], []
            for r in rows:
                xv, yv = r.get(pred, ""), r.get(outcome, "")
                if xv != "" and yv != "":
                    try:
                        xs.append(float(xv))
                        ys.append(float(yv))
                    except ValueError:
                        pass
            if len(xs) >= 3:
                b0 = a["coefficients"][0]["estimate"]
                b1 = a["coefficients"][1]["estimate"]
                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=180)
                ax1.scatter(xs, ys, alpha=0.55, s=18)
                x_min, x_max = min(xs), max(xs)
                ax1.plot([x_min, x_max], [b0 + b1 * x_min, b0 + b1 * x_max], linewidth=2.0)
                ax1.set_xlabel(pred)
                ax1.set_ylabel(outcome)
                ax1.set_title(f"OLS Fit: R^2={a['model_fit']['r_squared']}, p={a['model_fit']['p_omnibus']}")
                ax1.grid(alpha=0.25)

                yhat = [b0 + b1 * x for x in xs]
                resids = [y - yh for y, yh in zip(ys, yhat)]
                ax2.scatter(yhat, resids, alpha=0.55, s=18)
                ax2.axhline(0.0, linestyle="--", linewidth=1.2)
                ax2.set_xlabel("Fitted Values")
                ax2.set_ylabel("Residuals")
                ax2.set_title("Residuals vs. Fitted Diagnostics")
                ax2.grid(alpha=0.25)

                fig.tight_layout()
                out_png = args.out_dir / f"{aid}_ols_diagnostics.png"
                fig.savefig(out_png)
                plt.close(fig)
                generated.append(str(out_png))

    print(json.dumps({"status": "ok", "charts_generated": generated}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
