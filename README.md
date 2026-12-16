# Scientific Statistical Analysis & Interpretation Skill (`scientific-statistical-analysis`)

An auditable, reproducible Python + Agent Skill package for scientific
statistical analysis, read-only SQLite/CSV auditing, assumption-checked
hypothesis testing, effect-size and confidence-interval estimation, multiple-
comparison adjustment, sensitivity analysis, and publication-honest result
interpretation.

## Directory Layout

```text
.
├── SKILL.md                                     # Agent skill entrypoint & 6-phase playbook
├── SUBMISSION.md                                # Challenge submission statement (好任务 / 好作品 / 好效果)
├── README.md                                    # Quick-start & maintenance guide
├── references/
│   └── statistical_decision_guide.md            # Test routing trees, effect-size formulas & pitfalls
├── scripts/
│   ├── inspect_stats_input.py                   # Phase 0: Read-only SQLite + CSV/JSON forensics & snapshot
│   ├── stats_engine.py                          # Phase 2/3: Dual-backend statistical & interpretation engine
│   ├── verify_stats.py                          # Phase 4: Independent 9-invariant statistical auditor
│   ├── plot_helper.py                           # Optional matplotlib honest-chart PNG generator
│   └── run_self_test.py                         # Offline SQLite/CSV, cross-backend & edge-case tests
├── templates/
│   ├── analysis_spec_template.json              # Reusable declarative statistical plan template
│   └── result_contract_template.json            # Structured output_contract & provenance template
└── examples/
    └── synthetic_sqlite_case/                   # Minimal synthetic SQLite/CSV walkthrough (EXAMPLE ONLY)
        ├── build_synthetic_db.py
        ├── synthetic_sample.csv
        ├── data_dictionary.json
        ├── analysis_spec.json
        ├── example_command.md
        └── expected_output_preview.md
```

## Requirements & Installation

- **Runtime**: Python 3.8+ (tested on Python 3.12).
- **Preferred packages** (automatically detected in `scientific-python`): `numpy`,
  `scipy`, `matplotlib` (for optional diagnostic PNG charts).
- **Pure-stdlib mathematical fallback**: Every statistical routine in
  `scripts/stats_engine.py` includes an exact Python standard library fallback
  (cross-verified against `scipy+numpy`), so scripts never crash with
  `ModuleNotFoundError` even in minimal environments.
- **SQLite**: Uses built-in `sqlite3` in strict read-only URI mode (`?mode=ro`).

## Quick Verification (Synthetic Example)

```bash
python3 scripts/run_self_test.py
```

## Scope & Boundaries

- **Best suited for**: Descriptive statistics, assumption-verified 2-group
  (independent/paired) and $k \ge 3$ comparisons, correlation/OLS regression
  with robust SEs & VIF, contingency tables, sensitivity analyses, and SQLite
  scientific datasets.
- **Out of scope**: Prospective experimental design, sample-size/power
  planning, and full manuscript writing.
