SET threads=4; SET memory_limit='3GB';
ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS e (READ_ONLY);
CREATE TEMP TABLE c AS SELECT * FROM read_csv_auto('/path/to/VNERi/数据和代码/table_expansion_20261031/private/eicu_core.csv');
COPY (SELECT c.id,
 EXISTS(SELECT 1 FROM e.respiratoryCare r WHERE r.patientunitstayid=c.id AND r.ventstartoffset IS NOT NULL AND r.ventendoffset>r.ventstartoffset AND r.ventstartoffset<c.observation_end AND r.ventendoffset>c.tv_offset)
 OR EXISTS(SELECT 1 FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/carePlanGeneral.csv.gz') g WHERE g.patientunitstayid=c.id AND g.cplgroup IN ('Airway','Ventilation') AND (g.cplitemvalue LIKE 'Intubated%' OR g.cplitemvalue IN ('Ventilated - chronic dependency','Ventilated - with daily extubation evaluation','Ventilated - with no daily extubation trial','Non-invasive ventilation')) AND g.cplitemoffset>=c.tv_offset AND g.cplitemoffset<c.observation_end) AS vent_24h,
 EXISTS(SELECT 1 FROM e.medication m WHERE m.patientunitstayid=c.id AND m.drugordercancelled IS FALSE AND m.dosage IS NOT NULL AND regexp_matches(lower(m.drugname),'hydrocortisone|methylprednisolone|dexamethasone|prednisolone') AND regexp_matches(lower(COALESCE(m.routeadmin,'')),'iv|intravenou') AND COALESCE(m.drugstartoffset,m.drugorderoffset)<c.observation_end AND COALESCE(m.drugstopoffset,COALESCE(m.drugstartoffset,m.drugorderoffset)+10080)>c.tv_offset) AS steroid_24h,
 EXISTS(SELECT 1 FROM e.treatment t WHERE t.patientunitstayid=c.id AND t.treatmentoffset>=c.tv_offset AND t.treatmentoffset<c.observation_end AND regexp_matches(lower(t.treatmentstring),'crrt|continuous renal|c *v *v *h|c *a *v *h')) AS crrt_24h
 FROM c) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/eicu_treatments.csv' (HEADER);
COPY (SELECT o.patientid AS id,o.pharmaid,o.givenat,o.givendose,o.route,o.recordstatus
 FROM read_csv_auto('/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv',union_by_name=true,quote='"',escape='"') o
 JOIN read_csv_auto('/path/to/VNERi/数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv') c USING(patientid)
 WHERE o.pharmaid IN (1000383,1000431,1000432,1000433,1000434,1000435,1000929,1000325)
 AND o.givenat>=c.tv_datetime::TIMESTAMP AND o.givenat<c.tv_datetime::TIMESTAMP+INTERVAL '24 hours'
) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/hirid_steroid_records.csv' (HEADER);
