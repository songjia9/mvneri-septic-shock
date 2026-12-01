"""Run the unchanged eICU vital/infusion logic on the 2,235-person index.

Only input/output paths and assertions are adapted. The source DuckDB opens
read-only. I/O dose reconstruction and its provenance are handled separately.
"""

from pathlib import Path
import csv
import subprocess

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
OLD = PROJECT / "orders_1784_shock72_external_ng6"
SQL = PROJECT / "sql"
DB = Path("/path/to/physionet-data/eICU_2.0_database/eicu.db")
DUCKDB = Path("/opt/homebrew/bin/duckdb")

with (HERE / "index_raw.csv").open(newline="") as fh:
    index = list(csv.DictReader(fh))
assert len(index) == len({r["patientunitstayid"] for r in index}) == 2235

jobs = [
    (SQL / "sql02_eicu_vitals_hourly_v1_run.sql", "vitals_hourly.csv"),
    (SQL / "sql03_eicu_pressor_hourly_v1_run.sql", "pressor_hourly_infusion.csv"),
    (OLD / "03_extract_outcomes.sql", "outcomes_index.csv"),
    (OLD / "04_sustained_pressor.sql", "sustained_pressor_infusion.csv"),
]

for source, output in jobs:
    script = source.read_text(encoding="utf-8")
    if source.parent == SQL:
        replacements = {
            str(PROJECT / "results" / "tv_eicu.csv"): str(HERE / "index_raw.csv"),
            str(PROJECT / "results" / "vitals_hourly_eicu.csv"): str(HERE / "vitals_hourly.csv"),
            str(PROJECT / "results" / "pressor_hourly_eicu.csv"): str(HERE / "pressor_hourly_infusion.csv"),
            str(PROJECT / "results" / "unit_audit_eicu.csv"): str(HERE / "unit_audit_infusion.csv"),
        }
    else:
        replacements = {
            str(OLD / "index_raw.csv"): str(HERE / "index_raw.csv"),
            str(OLD / output.replace("_infusion.csv", ".csv")): str(HERE / output),
        }
        if output == "sustained_pressor_infusion.csv":
            replacements[str(OLD / "sustained_pressor.csv")] = str(HERE / output)
    for old, new in replacements.items():
        script = script.replace(old, new)
    assert str(HERE / "index_raw.csv") in script
    assert str(HERE / output) in script
    generated = HERE / (source.stem + "_2235.sql")
    generated.write_text(script, encoding="utf-8")
    result = subprocess.run(
        [str(DUCKDB), "-readonly", str(DB), "-batch", "-bail", "-f", str(generated)],
        text=True, capture_output=True,
    )
    (HERE / (source.stem + "_2235.log")).write_text(
        result.stdout + "\n" + result.stderr, encoding="utf-8"
    )
    if result.returncode:
        raise RuntimeError(f"{generated.name}: {result.stderr[-3000:]}")
    print("completed", generated.name)

for name in ("vitals_hourly.csv", "pressor_hourly_infusion.csv"):
    with (HERE / name).open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 2235 * 24, (name, len(rows))
    assert len({(r["patientunitstayid"], r["hr"]) for r in rows}) == len(rows)
    print(name, len(rows))
