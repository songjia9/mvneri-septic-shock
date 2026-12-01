SET threads=4;
CREATE TEMP TABLE cohort AS
SELECT id, tv, least(tv + INTERVAL '24 hours', outtime, coalesce(icu_death_time, outtime)) AS stop_time
FROM read_csv_auto('../../private/MIMIC-IV_posterior.csv') p
JOIN read_csv_auto('../../../../数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/icu_times.csv') t ON p.id=t.stay_id;

COPY (
 SELECT c.id, lower(trim(ce.value)) AS rhythm, count(*) AS observations
 FROM cohort c JOIN mimiciv_icu.chartevents ce ON ce.stay_id=c.id
 WHERE ce.itemid=220048 AND ce.charttime>=c.tv AND ce.charttime<c.stop_time AND nullif(trim(ce.value),'') IS NOT NULL
 GROUP BY c.id, rhythm
) TO 'private/mimic_rhythm.csv' (HEADER);

COPY (
 SELECT c.id, CAST(count(*) FILTER (WHERE i.itemid=221653) > 0 AS INTEGER) dob, CAST(count(*) FILTER (WHERE i.itemid=221986) > 0 AS INTEGER) mil
 FROM cohort c LEFT JOIN mimiciv_icu.inputevents i
 ON i.stay_id=c.id AND i.itemid IN (221653,221986) AND i.starttime<c.stop_time AND i.endtime>c.tv AND i.endtime>i.starttime
 AND COALESCE(lower(trim(i.statusdescription)),'') NOT IN ('rewritten','cancelled','canceled','bolus')
 AND (i.amount>0 OR i.rate>0)
 GROUP BY c.id
) TO 'private/mimic_drugs.csv' (HEADER);
