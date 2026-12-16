# Minimal Invocation Example (SYNTHETIC EXAMPLE ONLY)

> **Important Notice**: Everything in `examples/synthetic_sqlite_case/` is a
> **synthetic minimal example** illustrating the Skill interface, SQLite
> read-only ingestion, and verified statistical outputs. It is **NOT** a formal
> benchmark case or pre-computed formal answer.

## Step-by-Step Invocation (from Skill root `SKILL_DIR`)

```bash
# 1. (Optional) Materialize an ephemeral synthetic SQLite database in /tmp
python3 examples/synthetic_sqlite_case/build_synthetic_db.py \
  --out-db /tmp/demo_input/synthetic_demo.db

# 2. Forensic inspection (CSV + read-only SQLite)
python3 scripts/inspect_stats_input.py \
  --input-dir /tmp/demo_input \
  --work-dir /tmp/demo_work

# 3. Execute declarative statistical analysis
python3 scripts/stats_engine.py \
  --spec examples/synthetic_sqlite_case/analysis_spec.json \
  --out-dir /tmp/demo_output \
  --work-dir /tmp/demo_work

# 4. Independent 9-invariant statistical verification
python3 scripts/verify_stats.py \
  --output-dir /tmp/demo_output \
  --work-dir /tmp/demo_work \
  --strict
```

## Full Automated Self-Test (SQLite + CSV + Edge Cases + Cross-Backend Check)

```bash
python3 scripts/run_self_test.py
```

See [expected_output_preview.md](./expected_output_preview.md) for an
illustrative preview generated from this synthetic example.
