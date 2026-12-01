SET threads=4;
CREATE TEMP TABLE c AS
SELECT a.stay_id,b.tv,b.intime,b.outtime,b.icu_death_time,
 least(b.tv+INTERVAL '24h',b.outtime,coalesce(b.icu_death_time,b.outtime)) obs_end,
 w.weight_kg
FROM read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/all_cohort.csv') a
JOIN read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/icu_times.csv') b USING(stay_id)
LEFT JOIN (
 SELECT stay_id,first(weight_kg ORDER BY hour) weight_kg
 FROM read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/hourly.csv') GROUP BY stay_id
) w USING(stay_id)
WHERE a.analysis_set='main' AND a.is_primary=1;
COPY c TO '修改_1/R1-M2_三库新版入选/private/mimic_source.csv' (HEADER);
CREATE TEMP TABLE i AS
WITH mp AS (
 SELECT itemid,CASE WHEN label ILIKE '%norepinephrine%' THEN 'NE' WHEN label ILIKE '%phenylephrine%' THEN 'PHE'
 WHEN label ILIKE '%epinephrine%' THEN 'EPI' WHEN label ILIKE '%dopamine%' THEN 'DOP'
 WHEN label ILIKE '%vasopressin%' THEN 'VASO' WHEN label ILIKE '%metaraminol%' THEN 'MET'
 WHEN label ILIKE '%angiotensin%' THEN 'ANG2' END drug
 FROM mimiciv_icu.d_items WHERE linksto='inputevents')
SELECT c.stay_id,m.drug,epoch(a.starttime-c.tv) s,
 CASE WHEN a.endtime IS NOT NULL THEN epoch(a.endtime-c.tv) END en,
 a.statusdescription AS status,a.orderid,a.linkorderid,a.rate AS raw_rate,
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
WHERE m.drug IS NOT NULL AND rate>0 AND a.starttime<c.tv+INTERVAL '24h'
AND (a.endtime IS NULL OR (a.endtime>c.tv AND a.endtime>a.starttime));

COPY i TO '修改_1/R1-M2_三库新版入选/private/mimic_intervals.csv' (HEADER);
COPY (SELECT ce.stay_id,epoch(ce.charttime-c.tv) sec,ce.itemid,ce.valuenum
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id)
WHERE ce.itemid IN (220045,220051,225310,220180) AND ce.charttime>=c.tv
 AND ce.charttime<c.obs_end AND ce.valuenum IS NOT NULL)
TO '修改_1/R1-M2_三库新版入选/private/mimic_vitals.csv' (HEADER);
COPY (SELECT ce.stay_id,epoch(ce.charttime-c.tv) sec,trim(lower(ce.value)) v
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id)
WHERE ce.itemid IN (223758,228687) AND ce.charttime>=c.intime AND ce.charttime<c.obs_end AND ce.value IS NOT NULL)
TO '修改_1/R1-M2_三库新版入选/private/mimic_code.csv' (HEADER);
