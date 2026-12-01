ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS eicu (READ_ONLY);
CREATE TEMP VIEW t AS SELECT * FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/results/tv_eicu_corrected_v2_iv.csv');
CREATE TEMP VIEW vitalAperiodic AS SELECT patientunitstayid, observationoffset, noninvasivediastolic FROM read_csv_auto('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/vitalAperiodic.csv.gz');
WITH obs AS (
 SELECT v.patientunitstayid,CAST(FLOOR((v.observationoffset-t.tv_offset)/60.0) AS INT) AS hr,1 AS art,0 AS noninvasive
 FROM eicu.vitalPeriodic v JOIN t USING(patientunitstayid)
 WHERE t.tv_offset IS NOT NULL AND v.systemicdiastolic IS NOT NULL
   AND v.observationoffset>=t.tv_offset AND v.observationoffset<t.tv_offset+1440
 UNION ALL
 SELECT v.patientunitstayid,CAST(FLOOR((v.observationoffset-t.tv_offset)/60.0) AS INT) AS hr,0 AS art,1 AS noninvasive
 FROM vitalAperiodic v JOIN t USING(patientunitstayid)
 WHERE t.tv_offset IS NOT NULL AND v.noninvasivediastolic IS NOT NULL
   AND v.observationoffset>=t.tv_offset AND v.observationoffset<t.tv_offset+1440
), per_hour AS (
 SELECT patientunitstayid,hr,MAX(art) AS has_art,MAX(noninvasive) AS has_noninvasive
 FROM obs GROUP BY 1,2
), per_stay AS (
 SELECT t.patientunitstayid,t.in_main_window,COUNT(h.hr) AS n_any_hours,
        SUM(COALESCE(h.has_art,0)) AS n_art_hours,SUM(COALESCE(h.has_noninvasive,0)) AS n_noninvasive_hours
 FROM t LEFT JOIN per_hour h USING(patientunitstayid)
 WHERE t.tv_offset IS NOT NULL
 GROUP BY 1,2
)
SELECT 'all_with_tv' AS cohort,COUNT(*) AS n_stays,COUNT(*)*24 AS n_stay_hours,SUM(n_any_hours) AS n_hours_with_any_dap,
       ROUND(100.0*SUM(n_any_hours)/(COUNT(*)*24),1) AS any_dap_hour_pct,SUM(n_art_hours) AS art_hours,SUM(n_noninvasive_hours) AS noninvasive_hours,
       COUNT(*) FILTER(WHERE n_any_hours=0) AS n_zero_hour_stays,COUNT(*) FILTER(WHERE n_any_hours>=12) AS n_ge12,
       COUNT(*) FILTER(WHERE n_any_hours>=18) AS n_ge18,COUNT(*) FILTER(WHERE n_any_hours=24) AS n_all24,
       ROUND(MEDIAN(n_any_hours),1) AS median_hours
FROM per_stay
UNION ALL
SELECT 'in_main_window',COUNT(*),COUNT(*)*24,SUM(n_any_hours),ROUND(100.0*SUM(n_any_hours)/(COUNT(*)*24),1),SUM(n_art_hours),SUM(n_noninvasive_hours),
       COUNT(*) FILTER(WHERE n_any_hours=0),COUNT(*) FILTER(WHERE n_any_hours>=12),COUNT(*) FILTER(WHERE n_any_hours>=18),COUNT(*) FILTER(WHERE n_any_hours=24),ROUND(MEDIAN(n_any_hours),1)
FROM per_stay WHERE in_main_window=1;
