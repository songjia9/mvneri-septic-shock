.bail on
COPY (SELECT c.patientunitstayid id,max(s.sofa_24h) sofa_full_max_24h,count(s.hr) evaluated_hours
FROM read_csv_auto('/path/to/VNERi/数据和代码/model4871_refresh_20261018/eicu/trajectory_eligible.csv') c
LEFT JOIN sofa_hourly s ON c.patientunitstayid=s.patientunitstayid AND s.end_min BETWEEN c.tv_offset AND least(c.tv_offset+1440,c.unitdischargeoffset)
GROUP BY c.patientunitstayid ORDER BY c.patientunitstayid)
TO '/path/to/VNERi/数据和代码/sofa_correction_20261031/private/eicu_full_sofa_max_24h.csv' (HEADER);
