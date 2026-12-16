#!/usr/bin/env python3
"""Create an ephemeral synthetic SQLite database from synthetic_sample.csv.

SYNTHETIC EXAMPLE ONLY — NOT FORMAL BENCHMARK DATA.
Used to demonstrate read-only SQLite inspection and statistical analysis
without committing binary .db files into the text-only Skill submission.
"""

from __future__ import annotations

import argparse
import csv
import sqlite3
from pathlib import Path


def build_db(csv_path: Path, db_path: Path) -> None:
    if db_path.exists():
        db_path.unlink()
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    cur.execute(
        """
        CREATE TABLE variable_metadata (
            column_name TEXT PRIMARY KEY,
            unit TEXT,
            measurement_scale TEXT,
            description TEXT
        )
        """
    )
    meta_rows = [
        ("baseline_score", "score_pts", "interval", "Pre-intervention baseline measurement"),
        ("post_score", "score_pts", "interval", "Post-intervention follow-up measurement"),
        ("dose_mg_l", "mg/L", "ratio", "Administered concentration"),
        ("biomarker_y", "ng/mL", "ratio", "Primary continuous biomarker outcome"),
    ]
    cur.executemany("INSERT INTO variable_metadata VALUES (?, ?, ?, ?)", meta_rows)

    cur.execute(
        """
        CREATE TABLE measurements (
            sample_id TEXT,
            group_arm TEXT,
            baseline_score REAL,
            post_score REAL,
            dose_mg_l REAL,
            biomarker_y REAL,
            responder TEXT
        )
        """
    )
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            # Intentionally keep 'NA' as SQLite TEXT on one row to test dynamic-typing forensics!
            bm_val = None if r["sample_id"] == "P35" else (r["biomarker_y"] if r["biomarker_y"] == "NA" else float(r["biomarker_y"]))
            cur.execute(
                "INSERT INTO measurements VALUES (?, ?, ?, ?, ?, ?, ?)",
                (
                    r["sample_id"],
                    r["group_arm"],
                    float(r["baseline_score"]),
                    float(r["post_score"]),
                    float(r["dose_mg_l"]),
                    bm_val,
                    r["responder"],
                ),
            )
    conn.commit()
    conn.close()


def main() -> int:
    parser = argparse.ArgumentParser(description="Build ephemeral synthetic SQLite example DB.")
    parser.add_argument("--csv", type=Path, default=Path(__file__).resolve().parent / "synthetic_sample.csv")
    parser.add_argument("--out-db", type=Path, required=True)
    args = parser.parse_args()
    build_db(args.csv, args.out_db)
    print(f"Created synthetic SQLite DB at {args.out_db}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
