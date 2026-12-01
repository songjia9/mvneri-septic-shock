from pathlib import Path
import json,subprocess,csv
W=Path('/path/to/VNERi/数据和代码/table_expansion_20261031')
# Variable definition, bounds in final display units, used before distribution inspection.
vs=[('hr','Heart rate, beats/min',30,200),('sbp','Systolic blood pressure, mmHg',40,260),('dap','Diastolic blood pressure, mmHg',20,120),('map','Mean arterial pressure, mmHg',20,200),('rr','Respiratory rate, breaths/min',4,60),('temp','Temperature, °C',30,43),('spo2','Peripheral oxygen saturation, %',50,100)]
ls=[('wbc','White blood cell count, ×10⁹/L',.1,500,'max'),('hgb','Hemoglobin, g/L',10,250,'min'),('hct','Hematocrit, %',3,75,'min'),('platelet','Platelet count, ×10⁹/L',1,2000,'min'),('creatinine','Creatinine, µmol/L',5,4000,'max'),('urea','Urea, mmol/L',.1,200,'max'),('albumin','Albumin, g/L',1,80,'min'),('glucose','Glucose, mmol/L',.5,100,'max'),('sodium','Sodium, mmol/L',80,200,'max'),('potassium','Potassium, mmol/L',1,12,'max'),('chloride','Chloride, mmol/L',50,160,'min'),('bicarbonate','Bicarbonate, mmol/L',1,60,'min'),('calcium','Calcium, mmol/L',.5,5,'min'),('bilirubin','Total bilirubin, µmol/L',0,2000,'max'),('alt','Alanine aminotransferase, U/L',0,50000,'max'),('ast','Aspartate aminotransferase, U/L',0,50000,'max'),('inr','International normalized ratio',.3,30,'max'),('lactate','Lactate, mmol/L',.1,30,'max')]
rows=[dict(variable=v,label=label,low=lo,high=hi,aggregation='median',section='Vital signs, tv to 24 h') for v,label,lo,hi in vs]+[dict(variable=v,label=label,low=lo,high=hi,aggregation=ag,section='Laboratory values, tv to 24 h') for v,label,lo,hi,ag in ls]
with (W/'audit/variable_definitions.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Export only point values, not enter-time strings or free text. Statistical aggregation runs in RStudio.
qs=[]
for db in ['mimic','eicu']:
 for kind in ['vitals','labs']:
  infile=W/f'private/{db}_{kind}.parquet';outfile=W/f'private/{db}_{kind}.csv'
  time="date_diff('second',c.tv::TIMESTAMP,r.charttime)/3600.0" if db=='mimic' else '(r.charttime-c.tv_offset)/60.0'
  cols=f"r.id,{time} AS hour_decimal,r.variable,r.value"+(',r.priority' if kind=='vitals' else '')
  q=f"COPY (SELECT {cols} FROM read_parquet('{infile}') r JOIN read_csv_auto('{W/f'private/{db}_core.csv'}') c USING(id)) TO '{outfile}' (HEADER);"
  qs.append(q)
# HiRID dictionary, final units already SI. No urine/CSF laboratory measurements included.
hmap={200:('hr',0),100:('sbp',0),600:('sbp',1),120:('dap',0),620:('dap',1),110:('map',0),610:('map',1),410:('temp',0),7100:('temp',1),400:('temp',2),4000:('spo2',0),8280:('spo2',0),300:('rr',0),310:('rr',0),5685:('rr',0),20000700:('wbc',0),20000900:('hgb',0),24000836:('hgb',0),20000110:('platelet',0),20000600:('creatinine',0),20004100:('urea',0),20004300:('bilirubin',0),20005110:('glucose',0),24000523:('glucose',0),24000585:('glucose',0),20000400:('sodium',0),24000519:('sodium',0),24000658:('sodium',0),24000835:('sodium',0),24000866:('sodium',0),20000500:('potassium',0),24000520:('potassium',0),24000833:('potassium',0),24000867:('potassium',0),24000439:('chloride',0),24000521:('chloride',0),20004200:('bicarbonate',0),24000567:('inr',0),24000605:('albumin',0),20002600:('alt',0),24000330:('ast',0),24000524:('lactate',0),24000732:('lactate',0),24000485:('lactate',0),20005100:('calcium',0)}
vals=','.join(f"({i},'{v}',{pr})" for i,(v,pr) in hmap.items())
hraw=W/'private/hirid_observations.parquet'
qs.append(f"COPY (SELECT patientid AS id,epoch(charttime-tv)/3600.0 AS hour_decimal,m.variable,o.value,m.priority FROM read_parquet('{hraw}') o JOIN (VALUES {vals}) m(variableid,variable,priority) USING(variableid) WHERE charttime>=tv AND charttime<tv+INTERVAL '24 hours' AND (status & 34)=0) TO '{W/'private/hirid_values.csv'}' (HEADER);")
qs.append(f"COPY (SELECT patientid AS id,variableid,value,epoch(charttime-tv)/3600.0 AS hour_decimal FROM read_parquet('{hraw}') WHERE variableid IN (10000450,3845,15001552) AND (status & 34)=0) TO '{W/'private/hirid_aux.csv'}' (HEADER);")
(W/'scripts/07_export_for_R.sql').write_text("SET threads=4; SET memory_limit='3GB';\n"+'\n'.join(qs))
(W/'audit/hirid_variable_mapping.json').write_text(json.dumps(hmap,indent=2))
print('Prepared R inputs and pre-specified value screening definitions.')
