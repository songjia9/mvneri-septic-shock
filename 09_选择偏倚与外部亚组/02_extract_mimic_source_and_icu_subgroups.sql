
SET TimeZone='UTC';
SET threads=4;
CREATE TEMP TABLE c AS SELECT x.stay_id,x.tv::TIMESTAMP AS tv,x.t0::TIMESTAMP AS t0,
 x.subject_id,x.hadm_id, i.first_careunit, i.intime
 FROM read_csv_auto('数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv') x JOIN mimiciv_icu.icustays i USING(stay_id);
COPY (
WITH l AS (
 SELECT c.stay_id,max(bg.lactate) AS lactate FROM c
 JOIN mimiciv_derived.bg bg ON bg.subject_id=c.subject_id AND (bg.hadm_id=c.hadm_id OR bg.hadm_id IS NULL)
 WHERE bg.charttime BETWEEN c.t0-INTERVAL '24h' AND least(c.t0+INTERVAL '24h',c.tv+INTERVAL '24h')
 AND bg.lactate BETWEEN .1 AND 30 GROUP BY c.stay_id
)
SELECT c.stay_id,c.first_careunit,c.intime,l.lactate FROM c LEFT JOIN l USING(stay_id)
) TO '修改_1/B1-2_选择偏倚与中心聚类_20261128/private/mimic_specialty_lactate.csv' (HEADER);
