COPY (SELECT p.patientunitstayid,(x.cplitemoffset-p.tv_offset)*60 AS sec,lower(trim(x.cplitemvalue)) AS v
FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/carePlanGeneral.csv.gz') x
JOIN read_csv_auto('数据和代码/model4871_refresh_20261018/eicu/trajectory_eligible.csv') p USING(patientunitstayid)
WHERE lower(x.cplgroup)='care limitation' AND x.cplitemvalue IS NOT NULL
AND x.cplitemoffset<least(p.tv_offset+1440,p.unitdischargeoffset))
TO '修改_1/R1-M2_mVNERi三库重算/private/eicu_code.csv' (HEADER);
