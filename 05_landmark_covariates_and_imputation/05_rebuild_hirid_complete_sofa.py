"""Descriptive full rolling SOFA maximum at tv..tv+24h, using frozen HiRID rules.
Does not alter the original baseline covariate, cohort, or class assignments.
Respiratory cap 2 and omitted dobutamine remain explicitly preserved.
"""
from pathlib import Path
import sys,csv,json
from datetime import datetime,timedelta
D=Path('/path/to/VNERi/数据和代码');W=D/'sofa_correction_20261031'
sys.path.insert(0,str(D))
import q3b_hirid_sofa_v1_3_corrected as q
p=D/'model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv'
with p.open(encoding='utf-8-sig') as f:
 tv={r['patientid']:datetime.fromisoformat(r['tv_datetime']) for r in csv.DictReader(f)}
assert len(tv)==1902
scores,events,urine,counts=q.scan_observation(tv)
q.add_pairs(scores,events);q.add_pressors(scores,tv,tv)
with (W/'private/hirid_full_sofa_max_24h.csv').open('w') as f:
 wr=csv.writer(f);wr.writerow(['id','sofa_full_max_24h','evaluated_hours'])
 for pid in sorted(tv,key=int):
  data=scores.get(pid,q.new_scores());rolled={k:q.rolling_max(v) for k,v in data.items()}
  mp=bytearray(data['map_inv'])
  for i in range(q.SLOTS):
   if mp[i]==q.MISSING:mp[i]=data['map_noninv'][i]
  mr=q.rolling_max(mp);ur=q.rolling_urine(urine.get(pid,{}));vals=[]
  for k in range(48,73):
   cv=max([x for x in (mr[k],rolled['pressor'][k]) if x!=q.MISSING],default=q.MISSING)
   renal=max([x for x in (ur[k],rolled['renal_creat'][k]) if x!=q.MISSING],default=q.MISSING)
   parts=[rolled['resp'][k],rolled['coag'][k],rolled['liver'][k],cv,rolled['cns'][k],renal]
   if any(x!=q.MISSING for x in parts):vals.append(sum(x for x in parts if x!=q.MISSING))
  wr.writerow([pid,max(vals) if vals else '',len(vals)])
(W/'audit/hirid_full_sofa_definition.json').write_text(json.dumps(dict(n=1902,window='evaluation tv to tv+24h; 24h rolling component maxima',frozen_limitations=['respiratory SOFA capped at 2','dobutamine not included','ICU discharge/death times unavailable'],source=str(q.__file__),baseline_unchanged=True),indent=2))
print('HiRID descriptive full SOFA complete',flush=True)
