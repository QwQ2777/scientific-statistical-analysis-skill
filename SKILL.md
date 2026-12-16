---
name: scientific-statistical-analysis
description: >-
  Use this skill for rigorous scientific statistical analysis, SQLite/tabular
  data auditing, assumption-checked hypothesis testing, effect size and
  confidence interval estimation, multiple-comparison adjustment, sensitivity
  analysis, and publication-honest result interpretation. Automatically routes
  between parametric and non-parametric tests (2-group independent/paired,
  k>=3 ANOVA/Welch/Kruskal-Wallis with Holm/BH post-hoc, correlation, OLS
  regression with HC3/VIF diagnostics, chi-square/Fisher exact), binds matched
  effect sizes and 95% CIs to every conclusion, recommends honest charts, and
  independently verifies numerical and phrasing consistency before handoff.
---

# Scientific Statistical Analysis & Result Interpretation Skill

Deliver **reproducible, assumption-verified, effect-size-bound, and
independently audited** statistical analyses from raw scientific tables and
SQLite databases.

> **Core design principle**: Never jump straight from a raw file to an
> unverified p-value. Always inspect schemas/units/SQLite types first, audit
> missingness/duplicates/outliers without silent drops or zero-imputation,
> test statistical assumptions *before* selecting an inferential method, bind
> every p-value to a design-matched effect size and 95% confidence interval,
> run sensitivity analyses, and verify all reported numbers against the actual
> data before finalizing.

---

## 1. Scope & Non-Negotiable Statistical Guardrails

### In Scope
1. **Pre-analysis data & SQLite auditing**: Read-only SQLite schema/table/PRAGMA
   discovery (`?mode=ro`), CSV/TSV/JSON profiling, unit/type verification,
   missingness accounting, IQR/MAD outlier flagging, and exact/key duplicate
   detection.
2. **Descriptive statistics**: Sample size (`n_raw`, `n_valid`, `n_missing`),
   mean, SD, SE, 95% CI of mean, median, IQR (`Q1`, `Q3`), min/max, MAD,
   skewness, excess kurtosis—by overall cohort and per group, with explicit
   units and significant digits.
3. **Assumption-checked inferential statistics**:
   - Normality (Shapiro-Wilk / D'Agostino-Pearson) & variance homogeneity
     (Brown-Forsythe Levene) checked *prior* to method selection.
   - Automatic design-aware routing + companion robustness test across:
     - 2 independent groups (Welch's $t$ / Student's $t$ / Mann-Whitney $U$)
     - 2 paired groups (Paired $t$ / Wilcoxon signed-rank)
     - $k \ge 3$ independent groups (One-way ANOVA / Welch's ANOVA /
       Kruskal-Wallis $H$ + Games-Howell / Welch / Mann-Whitney post-hoc)
     - Continuous association & regression (Pearson $r$, Spearman $\rho$,
       Kendall $\tau_b$, OLS regression with classical + HC3 robust SEs,
       Breusch-Pagan & VIF diagnostics)
     - Categorical contingency tables (Pearson $\chi^2$ / Fisher's exact when
       expected count < 5)
   - Mandatory multiple-comparison adjustment (**Holm-Bonferroni** and
     **Benjamini-Hochberg FDR**) whenever testing $m > 1$ comparisons in a family.
4. **Effect sizes & confidence intervals**: Bound to every test—Hedges' $g$,
   Hodges-Lehmann median shift, Cliff's $\delta$, rank-biserial $r$,
   $\eta^2 / \omega^2 / \epsilon^2 / \eta_H^2$, $r / R^2 / \text{adj } R^2$,
   Cramér's $V$, Odds Ratio, Risk Difference—with exact formulas, direction, and
   95% CIs (analytical or fixed-seed bootstrap).
5. **Scientific result interpretation & chart guidance**: Distinguish
   statistical significance from practical magnitude; never equate $p < 0.05$
   with "proof"; never misread a 95% CI as an individual observation range;
   report sensitivity to outliers/duplicates, non-applicable conditions, and
   honest chart choices (box/violin + raw points + CI rather than bar-only plots).

### Out of Scope
- Experimental protocol design or prospective power/sample-size calculation.
- Full manuscript drafting or publication typesetting.

### Hard Scientific Integrity Rules
1. **Read-only `/input/`**: Never alter `/input/*` or open SQLite files in
   write mode. Snapshot raw inputs + SHA-256 to `/app/work/raw_snapshot/`.
2. **Read actual files and databases first**: Inspect `/input/case.json`,
   `task.md`, `environment/resources.yaml`, data dictionaries, CSVs, and actual
   SQLite tables before forming any hypothesis. Never guess column units or
   fabricate data from dataset labels.
3. **Never treat missing values as `0` or silently drop rows**: Explicitly
   report `n_raw`, `n_missing`, `n_analyzed`, and missingness mechanism caveats.
4. **Never blindly delete replicates or outliers**: Many real scientific
   datasets contain legitimate repeated feature combinations or extreme valid
   measurements. Follow explicit workorder/dictionary rules; when ambiguous,
   keep the primary dataset intact and report **sensitivity analyses** (with vs.
   without exact duplicates; with vs. without IQR/MAD flagged outliers).
5. **Never p-hack or misapply designs**: Never run a 2-sample $t$-test on
   $k \ge 3$ groups; never cherry-pick the test with the smallest $p$-value;
   report pre-specified primary test + robustness companion + adjusted $p$.
6. **Verify every reported number programmatically**: Run
   `scripts/verify_stats.py --strict` before handoff so report numbers, CI/p
   coherence, and `result.json` `output_contract` fields are machine-verified.

---

## 2. Runtime Paths & Bundled Toolkit

Locate `SKILL_DIR` at runtime (typically `/skills/weekly-skill`). All scripts
use `scipy`/`numpy` automatically when present in `scientific-python` and
include pure-Python stdlib mathematical fallbacks so they never crash on
missing optional packages.

| Script / Resource | Purpose |
|---|---|
| `scripts/inspect_stats_input.py` | Inventories `/input/`, snapshots files + SHA-256, inspects **SQLite** DBs read-only (`sqlite_master`, `PRAGMA table_info`, row counts, type mismatches, unit tables) and CSV/TSV/JSON profiles (`n_missing`, `n_duplicates`, IQR outliers, zero-variance cols). |
| `scripts/stats_engine.py` | Executes declarative `analysis_spec.json` on CSV/TSV/JSON or SQLite queries with fixed seed, running descriptive stats, assumption checks, auto-routed inferential tests, effect sizes + 95% CIs, Holm/BH corrections, outlier/duplicate sensitivity analyses, and programmatic JSON/Markdown reports. |
| `scripts/verify_stats.py` | Independently audits 9 hard invariants: sample accounting, assumption-before-test, effect-size+CI binding, multiple-comparison monotonicity, CI-to-$p$ coherence, independent data recomputation, anti-overclaim phrasing check, `output_contract` compliance, and MD/JSON numeric parity. |
| `scripts/plot_helper.py` | Generates reproducible, publication-honest PNG charts (group box+jitter+CI, Q-Q normality plots, scatter+CI band+residuals) via `matplotlib` when visual deliverables are requested. |
| `references/statistical_decision_guide.md` | Method selection decision trees, exact effect-size formulas, CI interpretation rules, SQLite field pitfalls, and chart selection matrix. |
| `templates/analysis_spec_template.json` | Reusable declarative statistical analysis specification template. |
| `templates/result_contract_template.json` | Reference structure for `/app/output/result.json`. |
| `examples/synthetic_sqlite_case/` | Minimal **synthetic** SQLite + CSV end-to-end walkthrough (illustrative only; never treat as formal test data). |

Standard execution directories:
- **Inputs (read-only)**: `/input/case.json`, `task.md`, `/input/*`, `environment/resources.yaml`.
- **Working directory**: `/app/work/` (snapshots, `inspection_report.json`, `analysis_spec.json`).
- **Final deliverables**: `/app/output/` (exact files required by `output_contract`, `statistical_results.json`, `statistical_report.md`, `verification_report.json`, optional rendered PNGs, and `/app/output/result.json`).

---

## 3. Budget-Aware 6-Phase Execution Playbook (64 Requests / 900s)

### Phase 0 — Environment, File & SQLite Forensics (Target: Requests 1–4)
1. Inspect `/input/case.json`, `task.md`, and `environment/resources.yaml`.
2. Run the forensic inspector:
   ```bash
   python3 "${SKILL_DIR}/scripts/inspect_stats_input.py" \
     --input-dir /input \
     --work-dir /app/work \
     --case-json /input/case.json
   ```
3. Read `/app/work/inspection_report.json`, data dictionaries, and SQLite
   schemas (`tables`, `columns`, SQLite storage affinities vs actual Python
   types, unit metadata tables, missing/duplicate/outlier previews).
4. Record `case_id` and every required `output_contract` key before coding.

### Phase 1 — Design Formulation & Field/Unit Verification (Target: Requests 5–12)
1. Map every research question in `task.md` to its exact statistical design:
   - Outcome variable(s) + exact unit + measurement scale
   - Grouping factor(s) & number of levels ($k=2$ vs $k \ge 3$) or pairing key
   - Predictor(s)/covariates for correlation/regression
   - Exact SQL query (if reading from SQLite—always use explicit `SELECT` column
     list and record the SQL verbatim in `analysis_spec.json`!)
2. Verify any ambiguity in units, coding (e.g., `0` vs missing, string numbers
   inside SQLite `TEXT` columns), exact duplicates, or extreme values. If a
   unit or field definition is genuinely absent from all input files, flag it
   explicitly under `uncertainty` / `manual_review_required` instead of guessing.

### Phase 2 — Declarative Analysis Specification (Target: Requests 13–20)
1. Consult `templates/analysis_spec_template.json` and
   `references/statistical_decision_guide.md`.
2. Write `/app/work/analysis_spec.json` specifying:
   - `source`: CSV/TSV/JSON path OR `{"type": "sqlite", "db_path": "...", "query": "SELECT ..."}`
   - `seed`: fixed integer (e.g. `42`) + `bootstrap_resamples` (e.g. `2000`)
   - `units`: `{column: unit_string}` from dictionary/metadata
   - `preprocessing`: missing tokens, duplicate handling (`keep_with_sensitivity`
     default, or `deduplicate_exact` if explicitly ordered), outlier flagging
     (`iqr_k: 1.5`, `mad_z: 3.5`, `run_outlier_sensitivity: true`)
   - `analyses`: list of explicit statistical tasks (`descriptive`,
     `two_group_independent`, `two_group_paired`, `multi_group_independent`,
     `correlation`, `ols_regression`, `contingency_table`).

### Phase 3 — Statistical Execution & Early Checkpoint (Target: Requests 21–34)
1. Run the statistical engine:
   ```bash
   python3 "${SKILL_DIR}/scripts/stats_engine.py" \
     --spec /app/work/analysis_spec.json \
     --out-dir /app/output \
     --work-dir /app/work
   ```
2. If charts are requested (or strengthen diagnostic evidence), generate clean
   high-DPI PNG plots (and inspect them if rendered):
   ```bash
   python3 "${SKILL_DIR}/scripts/plot_helper.py" \
     --work-dir /app/work \
     --out-dir /app/output/figures \
     --results-json /app/output/statistical_results.json
   ```
3. Immediately write a valid initial `/app/output/result.json` containing
   `case_id`, **every** `output_contract` field, honest `status`, `sources`,
   `uncertainty`, `change_records`, and verified statistical summary tables.

### Phase 4 — Independent 9-Invariant Verification & Refinement (Target: Requests 35–48)
1. Run the independent statistical verifier:
   ```bash
   python3 "${SKILL_DIR}/scripts/verify_stats.py" \
     --output-dir /app/output \
     --work-dir /app/work \
     --case-json /input/case.json \
     --require-result-json \
     --strict
   ```
2. Review all 9 invariants (`S1`–`S9`). Fix any contract gap, recomputation
   mismatch, missing adjustment, or overclaiming phrasing until exit code `0`
   (`"overall_status": "PASS"`).

### Phase 5 — Final Provenance & Handoff (Target: Requests 49–58)
1. Confirm `statistical_report.md` clearly translates every key statistical
   finding into domain-readable conclusions (effect direction, magnitude with
   units, 95% CI meaning, statistical vs practical significance, assumption
   verdict, sensitivity robustness, non-applicable boundaries, and items for
   human confirmation).
2. Confirm `/input/` is untouched and `/app/output/` contains all deliverables
   + `result.json` + `verification_report.json`.

---

## 4. Edge-Case & Failure-Handling Matrix

| Edge Case / Failure Mode | Required Detection & Handling |
|---|---|
| **Insufficient sample size ($n < 3$ per group or $n < 2$)** | Do not force parametric tests or crash. Skip Shapiro-Wilk when $n < 3$, emit `insufficient_sample_size` warning, report descriptive values only when $n < 2$, and note limitation in `uncertainty`. |
| **Zero within-group variance ($SD = 0$)** | Guard against division-by-zero in $t$/$F$/Hedges' $g$/Levene/Pearson $r$. Emit `zero_variance_group`, mark standardized $g$ or $r$ as `null` (`undefined_zero_variance`), fall back to non-parametric rank test / raw difference with explicit explanation. |
| **High missingness (>20% or all-null column)** | Never drop silently or impute with 0. Emit `high_missingness_warning` (or `all_null_column`), quantify `n_missing` & `missing_rate` per group, and warn about potential selection bias (MAR/MNAR). |
| **Assumptions violated (non-normal / heteroscedastic)** | Automatically route primary inference to Welch's $t$ / Welch's ANOVA / Mann-Whitney $U$ / Kruskal-Wallis $H$ / Spearman $\rho$ / HC3 robust regression while reporting parametric companion for transparency. |
| **Unknown field units or mixed SQLite types** | Detect numeric strings stored in SQLite `TEXT` columns, flag `unit_unspecified` when dictionary lacks units, refuse cross-unit arithmetic without conversion rule, and list under `manual_review_required`. |
| **SQLite connection failure / corrupt DB / missing table** | Catch `sqlite3.DatabaseError` / `OperationalError` cleanly, log `sqlite_connection_or_query_failed` with exact DB path & SQL error in `exceptions.json` and `result.json` (`status: "partial"` or `"blocked"`), and fall back to verified CSV snapshot if present. |
| **Small expected cell counts in contingency table (<5)** | Automatically route 2×2 tables to Fisher's exact test and flag $\chi^2$ approximation invalidity on $r \times c$ tables. |

---

## 5. Additional Resources in This Skill

- Method selection & effect-size reference: [references/statistical_decision_guide.md](./references/statistical_decision_guide.md)
- Analysis specification template: [templates/analysis_spec_template.json](./templates/analysis_spec_template.json)
- Output contract template: [templates/result_contract_template.json](./templates/result_contract_template.json)
- Minimal synthetic SQLite + CSV walkthrough (example only): [examples/synthetic_sqlite_case/example_command.md](./examples/synthetic_sqlite_case/example_command.md)
