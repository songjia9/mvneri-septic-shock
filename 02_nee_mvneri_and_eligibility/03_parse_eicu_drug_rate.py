from pathlib import Path
import re, subprocess
root = Path("修改_1/R1-M2_输注时长配对审核")
base = Path("数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6")
v8 = "数据和代码/model4871_refresh_20261018/eicu/trajectory_eligible.csv"
sql = (base / "sql03_eicu_pressor_hourly_v1_run_2235.sql").read_text()
sql = sql[sql.index("CREATE OR REPLACE TEMP VIEW tv"):sql.index("-- 小时 LOCF")]
sql = re.sub(r"CREATE OR REPLACE TEMP VIEW tv AS.*?;",f"CREATE OR REPLACE TEMP VIEW tv AS SELECT * FROM read_csv_auto('{v8}');",sql,count=1,flags=re.S)
sql = sql.replace("i.drugname, i.drugrate,", "i.drugname, i.drugrate, TRY_CAST(i.infusionrate AS DOUBLE) AS ml_rate,")
sql = sql.replace("i.infusionoffset >= t.tv_offset", "i.infusionoffset >= t.tv_offset-120")
sql = sql.replace("i.infusionoffset < t.tv_offset + 1440", "i.infusionoffset < least(t.unitdischargeoffset, t.tv_offset + 1560)")
sql = sql.replace("LIKE '%off%' OR", "SIMILAR TO '.*(off|stop).*' OR")
sql = "SET threads=3;\n" + sql + f"""
COPY (SELECT p.patientunitstayid, p.infusionoffset-t.tv_offset AS mn, p.drug_class,
 p.dose_status, p.rate_std,
 CASE WHEN p.rate_num>0 AND p.ml_rate=0 OR p.rate_num=0 AND p.ml_rate>0
 THEN true ELSE false END AS conflict
 FROM prec_std p JOIN tv t USING(patientunitstayid)
 WHERE p.drug_class IS NOT NULL)
 TO '{root}/private/eicu_doses.csv' (HEADER);
COPY (SELECT a.patientunitstayid, a.observationoffset-t.tv_offset AS mn,
 a.systemicdiastolic AS art,a.heartrate AS hr
 FROM vitalperiodic a JOIN tv t USING(patientunitstayid)
 WHERE a.observationoffset>=t.tv_offset AND a.observationoffset<least(t.unitdischargeoffset,t.tv_offset+1440)
 AND (a.systemicdiastolic IS NOT NULL OR a.heartrate IS NOT NULL))
 TO '{root}/private/eicu_vitals.csv' (HEADER);
COPY (SELECT a.patientunitstayid, a.observationoffset-t.tv_offset AS mn,
 a.noninvasivediastolic AS nip
 FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/vitalAperiodic.csv.gz') a JOIN tv t USING(patientunitstayid)
 WHERE a.observationoffset>=t.tv_offset AND a.observationoffset<least(t.unitdischargeoffset,t.tv_offset+1440)
 AND a.noninvasivediastolic IS NOT NULL)
 TO '{root}/private/eicu_nip.csv' (HEADER);
"""
with (root / "eicu_extract.sql").open("w") as f:
    f.write(sql)
subprocess.run(["duckdb","-bail","-readonly","/path/to/physionet-data/eICU_2.0_database/eicu.db","-f",str(root/"eicu_extract.sql")],check=True)
