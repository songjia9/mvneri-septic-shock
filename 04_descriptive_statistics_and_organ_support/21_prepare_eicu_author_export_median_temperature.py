from pathlib import Path
import csv
import hashlib
import json
import shutil

from openpyxl import Workbook, load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.table import Table, TableStyleInfo

ROOT = Path('/path/to/VNERi')
PUB = ROOT / 'Manuscript_results_20261029'
WORK = ROOT / '数据和代码/table1_S3_update_20261101'
TABLE_WORK = ROOT / '数据和代码/table_expansion_20261031'
EXCEL = Path('/path/to/author-exports/eicu_export_7565_20261101_224552.xlsx')
for folder in ('private', 'audit', 'exports', 'backup'):
    (WORK / folder).mkdir(parents=True, exist_ok=True)


def read_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


manifest_path = WORK / 'audit/before_publication_hashes.json'
if not manifest_path.exists():
    hashes = {str(p.relative_to(PUB)): sha(p) for p in PUB.rglob('*') if p.is_file()}
    manifest_path.write_text(json.dumps(hashes, indent=2))
for source in (PUB / 'table_expansion_20261031', PUB / 'main',
               PUB / 'supplement', PUB / 'scripts', TABLE_WORK / 'scripts'):
    relative = source.relative_to(ROOT)
    target = WORK / 'backup' / relative
    if not target.exists():
        shutil.copytree(source, target)
for name in ('table_analysis_data.rds', 'table_analysis_data.csv'):
    src = TABLE_WORK / 'private' / name
    dst = WORK / 'backup' / name
    if not dst.exists():
        shutil.copy2(src, dst)

# Export exactly the requested three MIMIC identifiers; no clinical records in this workbook.
rows = read_rows(TABLE_WORK / 'private/mimic_core.csv')
posterior = read_rows(ROOT / '数据和代码/model4871_refresh_20261018/inputs/posterior_ng6_4871.csv')
assert len(rows) == 4871
assert {int(r['id']) for r in rows} == {int(r['stay_id']) for r in posterior}
identifiers = sorted((int(r['subject_id']), int(r['hadm_id']), int(r['id'])) for r in rows)
assert all(len({r[k] for r in identifiers}) == 4871 for k in range(3))
wb = Workbook()
ws = wb.active
ws.title = 'MIMIC 4871 IDs'
ws.append(['subject_id', 'hadm_id', 'stay_id'])
for row in identifiers:
    ws.append(row)
for row in ws:
    for cell in row:
        cell.font = Font(name='Arial', size=11, bold=cell.row == 1)
        cell.alignment = Alignment(horizontal='center', vertical='center')
        cell.number_format = '0' if cell.row > 1 else 'General'
for column in ('A', 'B', 'C'):
    ws.column_dimensions[column].width = 21
ws.freeze_panes = 'A2'
tab = Table(displayName='MIMICIdentifiers', ref=f'A1:C{ws.max_row}')
tab.tableStyleInfo = TableStyleInfo(name='TableStyleMedium2', showRowStripes=True)
ws.add_table(tab)
ws.print_title_rows = '1:1'
ws.sheet_properties.pageSetUpPr.fitToPage = True
ws.page_setup.fitToWidth = 1
ws.page_setup.fitToHeight = 0
output = WORK / 'exports/MIMIC_IV_4871_subject_hadm_stay_IDs.xlsx'
wb.save(output)
check = load_workbook(output, read_only=True, data_only=True)
assert list(check.active.values)[1:] == identifiers
check.close()

# Use the investigator's replacement median-temperature export.
source = load_workbook(EXCEL, read_only=True, data_only=True)
it = source.active.values
header = next(it)
values = [dict(zip(header, r)) for r in it]
source.close()
expected = {int(r['id']) for r in read_rows(TABLE_WORK / 'private/eicu_core.csv')}
assert len(values) == 976 and len({r['patientunitstayid'] for r in values}) == 976
assert {int(r['patientunitstayid']) for r in values} == expected
with (WORK / 'private/eicu_temperature_supplied.csv').open('w', newline='') as stream:
    writer = csv.writer(stream)
    writer.writerow(['patientunitstayid', 'temperature_median'])
    for row in values:
        writer.writerow([int(row['patientunitstayid']), float(row['temperature_median'])])
audit = {
    'source': str(EXCEL), 'source_sha256': sha(EXCEL),
    'eicu_rows': 976, 'eicu_unique_stays': 976, 'matched_to_frozen_cohort': True,
    'source_temperature_missing': 0,
    'source_definition_confirmed_by_investigator': 'Median temperature; replaces first-temperature file',
    'existing_valid_range_C': [30, 43],
    'values_outside_existing_range': [float(r['temperature_median']) for r in values
                                      if not 30 <= float(r['temperature_median']) <= 43],
    'mimic_identifiers': 4871, 'mimic_unique_subjects': 4871,
    'mimic_id_workbook': str(output),
}
(WORK / 'audit/input_audit.json').write_text(json.dumps(audit, indent=2))
print(json.dumps(audit, indent=2))
