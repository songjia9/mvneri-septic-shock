from pathlib import Path
from datetime import datetime
import csv
import hashlib
import json
import math
import shutil

from openpyxl import load_workbook

ROOT = Path('/path/to/VNERi')
PUB = ROOT / 'Manuscript_results_20261029'
TABLE = ROOT / '数据和代码/table_expansion_20261031'
WORK = ROOT / '数据和代码/mimic_anthropometry_los_update_20261101'
EXCEL = Path('/path/to/author-exports/mimiciv_export_32911_20261101_230425.xlsx')
for sub in ('private', 'audit', 'backup'):
    (WORK / sub).mkdir(parents=True, exist_ok=True)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def numeric(value):
    if value is None or value == '':
        return None
    value = float(value)
    return value if math.isfinite(value) else None


manifest = WORK / 'audit/before_publication_hashes.json'
if not manifest.exists():
    manifest.write_text(json.dumps({str(p.relative_to(PUB)): sha(p)
                                   for p in PUB.rglob('*') if p.is_file()}, indent=2))
for path in (PUB / 'table_expansion_20261031', PUB / 'main', PUB / 'supplement',
             PUB / 'scripts', TABLE / 'scripts'):
    dest = WORK / 'backup' / path.relative_to(ROOT)
    if not dest.exists():
        shutil.copytree(path, dest)
for name in ('table_analysis_data.csv', 'table_analysis_data.rds'):
    dest = WORK / 'backup' / name
    if not dest.exists():
        shutil.copy2(TABLE / 'private' / name, dest)

book = load_workbook(EXCEL, read_only=True, data_only=True)
it = book.active.values
header = next(it)
source = [dict(zip(header, row)) for row in it]
book.close()
old = {int(r['id']): r for r in read_csv(TABLE / 'private/mimic_core.csv')}
posterior = read_csv(ROOT / '数据和代码/model4871_refresh_20261018/inputs/posterior_ng6_4871.csv')
assert len(source) == 4871 and len({r['stay_id'] for r in source}) == 4871
assert {r['stay_id'] for r in source} == set(old) == {int(r['stay_id']) for r in posterior}
assert all(int(r['subject_id']) == int(old[r['stay_id']]['subject_id'])
           and int(r['hadm_id']) == int(old[r['stay_id']]['hadm_id']) for r in source)

staged = []
for row in source:
    admit, discharge, exit = (row[k] for k in ('admittime', 'dischtime', 'icu_outtime'))
    assert all(isinstance(t, datetime) for t in (admit, discharge, exit))
    los = (discharge - admit).total_seconds() / 86400
    assert abs(los - numeric(row['los_hospital'])) < 1e-7
    # Dates match the prior source. Preserve ICU-order flags for audit only.
    assert admit == datetime.fromisoformat(old[row['stay_id']]['admittime'])
    assert discharge == datetime.fromisoformat(old[row['stay_id']]['dischtime'])
    weight = numeric(row['weight'])
    staged.append({
        'subject_id': int(row['subject_id']), 'hadm_id': int(row['hadm_id']),
        'stay_id': int(row['stay_id']), 'height_cm_raw': numeric(row['height']),
        'weight_kg_raw': weight, 'admittime': admit.isoformat(sep=' '),
        'dischtime': discharge.isoformat(sep=' '), 'icu_outtime': exit.isoformat(sep=' '),
        'hospital_los_days_raw': los,
        'hospital_discharge_before_icu_exit': int(discharge < exit),
        'negative_hospital_los': int(los < 0),
        'investigator_rejected_weight': int(weight in (1.0, 2.0)),
    })
with (WORK / 'private/mimic_replacement_values.csv').open('w', newline='') as stream:
    writer = csv.DictWriter(stream, fieldnames=list(staged[0]))
    writer.writeheader(); writer.writerows(staged)
invalid_weights = [r for r in staged if r['investigator_rejected_weight']]
conflicts = [r for r in staged if r['hospital_discharge_before_icu_exit']]
assert len(invalid_weights) == 2 and len(conflicts) == 1607
audit = {
    'source': str(EXCEL), 'source_sha256': sha(EXCEL), 'matched_rows': 4871,
    'three_identifiers_exactly_match_frozen_cohort': True,
    'height_raw_observed': sum(r['height_cm_raw'] is not None for r in staged),
    'weight_raw_observed': sum(r['weight_kg_raw'] is not None for r in staged),
    'hospital_dates_raw_missing': 0, 'hospital_dates_unchanged_from_old_source': True,
    'negative_hospital_los': sum(r['negative_hospital_los'] for r in staged),
    'hospital_discharge_before_icu_exit': len(conflicts),
    'investigator_decision_hospital_los': 'Latest decision: use hospital discharge minus admission; exclude only missing or negative hospital durations',
    'hospital_discharge_order_flag_used_for_exclusion': False,
    'investigator_decision_weight': 'Set 1 kg and 2 kg adult weight records missing',
    'investigator_rejected_weight_count': len(invalid_weights),
    'remaining_screening_rules': {'weight_kg': '(0,300]', 'height_cm': '[80,250]', 'BMI': '[10,80]'},
    'BMI_formula': 'weight_kg / (height_cm/100)^2',
    'scope': 'Descriptive weight, BMI and hospital length of stay; frozen dose/trajectory/prognosis data not replaced',
}
(WORK / 'audit/input_audit.json').write_text(json.dumps(audit, indent=2))
print(json.dumps(audit, indent=2))
