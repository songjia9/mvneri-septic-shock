SET TimeZone='UTC';
SET threads=4;
CREATE TEMP TABLE c AS
SELECT b.stay_id,b.tv,b.landmark_time,any_value(a.weight_kg) AS weight_kg
FROM read_csv_auto('修改_1/V14_地标前协变量修正_20261128/private/main_mimic.csv') b
LEFT JOIN read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/hourly.csv') a USING(stay_id)
GROUP BY b.stay_id,b.tv,b.landmark_time;
CREATE TEMP TABLE i AS
WITH mp AS (
 SELECT itemid,CASE WHEN label ILIKE '%norepinephrine%' THEN 'NE' WHEN label ILIKE '%phenylephrine%' THEN 'PHE'
 WHEN label ILIKE '%epinephrine%' THEN 'EPI' WHEN label ILIKE '%dopamine%' THEN 'DOP'
 WHEN label ILIKE '%vasopressin%' THEN 'VASO' WHEN label ILIKE '%metaraminol%' THEN 'MET'
 WHEN label ILIKE '%angiotensin%' THEN 'ANG2' END drug
 FROM mimiciv_icu.d_items WHERE linksto='inputevents')
SELECT c.stay_id,m.drug,epoch(a.starttime-c.tv) s,
 CASE WHEN a.endtime IS NOT NULL THEN epoch(a.endtime-c.tv) END en,
 a.statusdescription AS status,a.orderid,a.linkorderid,
 CASE
 WHEN m.drug='VASO' THEN CASE WHEN lower(trim(rateuom)) IN ('units/min','unit/min','u/min') THEN rate
 WHEN lower(trim(rateuom)) IN ('units/hour','units/hr','u/hr','u/hour','unit/hour') THEN rate/60.0 END
 WHEN m.drug='ANG2' THEN CASE WHEN lower(trim(rateuom))='ng/kg/min' THEN rate/1000.0
 WHEN lower(trim(rateuom))='ng/min' THEN rate/1000.0/c.weight_kg
 WHEN lower(trim(rateuom))='mcg/kg/min' THEN rate WHEN lower(trim(rateuom))='mcg/min' THEN rate/c.weight_kg END
 ELSE CASE WHEN lower(trim(rateuom))='mcg/kg/min' THEN rate WHEN lower(trim(rateuom))='mcg/min' THEN rate/c.weight_kg
 WHEN lower(trim(rateuom))='mg/kg/min' AND rate<1 THEN rate WHEN lower(trim(rateuom))='mg/min' THEN rate*1000.0/c.weight_kg
 WHEN lower(trim(rateuom)) IN ('mcg/kg/hr','mcg/kg/hour') THEN rate/60.0 WHEN lower(trim(rateuom))='ng/kg/min' THEN rate/1000.0 END
 END * CASE m.drug WHEN 'PHE' THEN .1 WHEN 'DOP' THEN .01 WHEN 'MET' THEN .125 WHEN 'VASO' THEN 2.5 WHEN 'ANG2' THEN 10 ELSE 1 END r
FROM mimiciv_icu.inputevents a JOIN c USING(stay_id) JOIN mp m USING(itemid)
WHERE m.drug IS NOT NULL AND (rate>0 OR rate IS NULL) AND a.starttime<c.landmark_time
AND (a.endtime IS NULL OR (a.endtime>=c.landmark_time AND a.endtime>a.starttime));

-- The one-sided landmark limit includes ongoing infusions ending at the
-- boundary and excludes infusions starting at that boundary.
CREATE TEMP TABLE snapshot AS
WITH classified AS (
 SELECT stay_id,drug,r,
   coalesce(en>=86400 AND r>0 AND isfinite(r)
   AND lower(coalesce(status,'')) NOT IN ('bolus','rewritten'),false) AS valid
 FROM i
), by_drug AS (
 SELECT stay_id,drug,sum(r) FILTER (WHERE valid) AS nee,
   count(*) FILTER (WHERE NOT valid) AS ambiguous,count(*) FILTER (WHERE valid) AS courses
 FROM classified GROUP BY ALL
)
SELECT stay_id,sum(nee) AS nee_positive,sum(ambiguous)::int AS n_ambiguous,
 bool_or(courses>1) AS same_drug_overlap FROM by_drug GROUP BY stay_id;

CREATE TEMP TABLE pressure AS
SELECT ce.stay_id,epoch(ce.charttime-c.tv) AS seconds, ce.itemid,ce.valuenum
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id)
WHERE ce.itemid IN (220052,220181,225312) AND ce.charttime>=c.landmark_time-INTERVAL '1h'
 AND ce.charttime<c.landmark_time AND ce.valuenum>0 AND ce.valuenum<300;
CREATE TEMP TABLE map_last AS
WITH latest AS (SELECT stay_id,max(seconds) AS seconds FROM pressure GROUP BY stay_id)
SELECT p.stay_id,l.seconds AS map_seconds,
  coalesce(median(p.valuenum) FILTER (WHERE itemid IN (220052,225312)),median(p.valuenum)) AS landmark_map
FROM latest l JOIN pressure p USING(stay_id,seconds) GROUP BY p.stay_id,l.seconds;

COPY (SELECT c.stay_id,s.nee_positive,coalesce(s.n_ambiguous,0) AS n_ambiguous,
 coalesce(s.same_drug_overlap,false) AS same_drug_overlap,m.map_seconds,m.landmark_map
 FROM c LEFT JOIN snapshot s USING(stay_id) LEFT JOIN map_last m USING(stay_id)
 ORDER BY c.stay_id)
TO '修改_1/B1-1_地标增量与简化轨迹对照_20261128/private/landmark_snapshot.csv' (HEADER);

CREATE TEMP TABLE clock AS
SELECT a.stay_id,a.tv,a.outtime,a.icu_death_time
FROM read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/icu_times.csv') a
JOIN read_csv_auto('修改_1/R1-M2_三库统一有效在药窗_LCMM/private/MIMIC-IV_cohort.csv') b ON b.id=a.stay_id;
COPY (
SELECT ce.stay_id,epoch(ce.charttime-clock.tv) AS sec,ce.itemid,ce.valuenum AS val
FROM mimiciv_icu.chartevents ce JOIN clock USING(stay_id)
WHERE ce.itemid IN (220052,220181,225312) AND ce.charttime>=clock.tv
AND ce.charttime<least(clock.tv+INTERVAL '24h',clock.outtime,coalesce(clock.icu_death_time,clock.outtime))
AND ce.valuenum>0 AND ce.valuenum<300
) TO '修改_1/B1-1_地标增量与简化轨迹对照_20261128/private/mimic_map.csv' (HEADER);
COPY (
WITH x AS (
 SELECT c.stay_id,s.endtime,s.noncv_observed,s.n_organs
 FROM c JOIN read_parquet('数据和代码/sofa_correction_20261031/private/mimic_hourly_sofa_rebuilt.parquet') s USING(stay_id)
 WHERE s.hr>=0 AND s.endtime BETWEEN c.tv AND c.landmark_time AND s.noncv_observed IS NOT NULL
), labs AS (
 SELECT a.stay_id,max(l.valuenum) AS lactate_24h,count(*) AS lactate_count
 FROM read_csv_auto('修改_1/V14_地标前协变量修正_20261128/private/main_mimic.csv') a
 JOIN mimiciv_hosp.labevents l ON l.subject_id=a.subject_id AND (l.hadm_id=a.hadm_id OR l.hadm_id IS NULL)
 WHERE l.itemid=50813 AND l.valuenum>0 AND l.valuenum<=35 AND l.charttime BETWEEN a.tv AND a.landmark_time
 AND l.storetime<=a.landmark_time GROUP BY a.stay_id
), scores AS (
 SELECT stay_id,max(noncv_observed) AS sofa_24max,
 arg_max(noncv_observed,endtime) AS sofa_24end,max(endtime) AS sofa_end_time,
 arg_max(n_organs,endtime) AS sofa_end_organs,count(*) AS sofa_hours
 FROM x GROUP BY stay_id
)
SELECT c.stay_id,sofa_24max,sofa_24end,epoch(c.landmark_time-sofa_end_time)/3600 AS sofa_end_gap,
 sofa_end_organs,sofa_hours,lactate_24h,lactate_count
FROM c LEFT JOIN scores USING(stay_id) LEFT JOIN labs USING(stay_id)
) TO '修改_1/B1-1_地标增量与简化轨迹对照_20261128/private/mimic_endpoints.csv' (HEADER);
