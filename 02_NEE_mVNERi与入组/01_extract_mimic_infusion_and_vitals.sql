SET threads=4;
CREATE TEMP TABLE h AS
SELECT a.stay_id,a.hour,a.nee old_nee,a.observation_hours obs_h,a.mvneri old_y,a.dap_valid,a.hr_valid,
  a.weight_kg,b.tv,b.event_h,'C'||p.class AS trajectory
FROM read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/hourly.csv') a
JOIN read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/main_cohort.csv') b USING(stay_id)
JOIN read_csv_auto('数据和代码/model4871_refresh_20261018/inputs/posterior_ng6_4871.csv') p USING(stay_id);
CREATE TEMP TABLE c AS SELECT DISTINCT stay_id,tv,event_h,weight_kg FROM h;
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
WHERE m.drug IS NOT NULL AND rate>0 AND a.starttime<c.tv+INTERVAL '24h'
AND (a.endtime IS NULL OR (a.endtime>c.tv AND a.endtime>a.starttime));
CREATE TEMP TABLE p AS
SELECT h.stay_id,h.hour,drug,greatest(3600*h.hour,i.s) s,
 least(3600*(h.hour+h.obs_h),coalesce(i.en,3600*(h.hour+h.obs_h))) e, r,status,orderid,linkorderid,
 i.en IS NULL unknown_end
FROM h JOIN i ON i.stay_id=h.stay_id AND i.s<3600*(h.hour+h.obs_h) AND (i.en IS NULL OR i.en>3600*h.hour)
WHERE h.obs_h>0;
CREATE TEMP TABLE j AS
SELECT stay_id,hour,
 sum((e-s)*r) nee_seconds_rep,
 count(*) FILTER(WHERE unknown_end) n_unknown_end,
 count(*) FILTER(WHERE r IS NULL OR NOT isfinite(r)) n_unknown_rate,
 count(*) FILTER(WHERE lower(coalesce(status,'')) IN ('bolus','rewritten')) n_excluded_status
FROM p WHERE e>s GROUP BY ALL;
-- Union time, with any overlap within the same drug flagged for review.
CREATE TEMP TABLE prior AS
SELECT *, max(e) OVER(PARTITION BY stay_id,hour ORDER BY s,e ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) prev,
 max(e) OVER(PARTITION BY stay_id,hour,drug ORDER BY s,e ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) drug_prev
FROM p WHERE e>s AND r>0 AND isfinite(r) AND NOT unknown_end AND lower(coalesce(status,'')) NOT IN ('bolus','rewritten');
CREATE TEMP TABLE active AS
SELECT stay_id,hour,sum(greatest(0,e-greatest(s,coalesce(prev,s)))) active_sec,
 bool_or(s+0.001<drug_prev) same_drug_overlap,
 sum((e-s)*r) integrated
FROM prior GROUP BY ALL;
CREATE TEMP TABLE v AS
SELECT ce.stay_id,floor(epoch(ce.charttime-c.tv)/3600)::int AS "hour",
 epoch(ce.charttime-c.tv) sec,ce.itemid,ce.valuenum
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id) JOIN read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/icu_times.csv') dt USING(stay_id)
WHERE ce.itemid IN (220045,220051,225310,220180) AND ce.charttime>=c.tv
AND ce.charttime<c.tv+INTERVAL '24h' AND ce.charttime<coalesce(dt.icu_death_time,dt.outtime) AND ce.valuenum IS NOT NULL;
CREATE TEMP TABLE vm AS
SELECT stay_id,hour,
 coalesce(median(valuenum) FILTER(WHERE itemid IN (220051,225310)),
          median(valuenum) FILTER(WHERE itemid=220180)) d_full,
 median(valuenum) FILTER(WHERE itemid=220045) hr_full
FROM v GROUP BY ALL;
CREATE TEMP TABLE va AS
SELECT stay_id,hour,
 coalesce(median(valuenum) FILTER(WHERE itemid IN (220051,225310)),
          median(valuenum) FILTER(WHERE itemid=220180)) d_on,
 median(valuenum) FILTER(WHERE itemid=220045) hr_on
FROM v SEMI JOIN prior u ON u.stay_id=v.stay_id AND u.hour=v.hour AND v.sec>=u.s AND v.sec<u.e GROUP BY ALL;
-- Final hour of any charted positive episode: after its last positive second,
-- the next hour starts with no overlap or the window finishes after infusion stops.
CREATE TEMP TABLE last_hr AS
SELECT p.stay_id,p.hour,max(p.e) any_end FROM p WHERE e>s GROUP BY ALL;
COPY (SELECT h.*,coalesce(j.nee_seconds_rep,0)/nullif(h.obs_h*3600,0) reproduced_nee,
  coalesce(j.n_unknown_rate,0) unknown_rate,coalesce(j.n_unknown_end,0) unknown_end,coalesce(j.n_excluded_status,0) excluded_status,
  coalesce(a.same_drug_overlap,false) same_drug_overlap,a.active_sec,a.integrated,
  vm.d_full,vm.hr_full,va.d_on,va.hr_on,
  z.any_end < (h.hour+h.obs_h)*3600-0.001 AND max(z.any_end) OVER(PARTITION BY h.stay_id ORDER BY h.hour ROWS BETWEEN 1 FOLLOWING AND UNBOUNDED FOLLOWING) IS NULL AS end_before_hour_end_last_24
 FROM h LEFT JOIN j USING(stay_id,hour) LEFT JOIN active a USING(stay_id,hour)
 LEFT JOIN vm USING(stay_id,hour) LEFT JOIN va USING(stay_id,hour) LEFT JOIN last_hr z USING(stay_id,hour)
 ORDER BY stay_id,hour)
TO '修改_1/R1-M2_输注时长配对审核/private/mimic_hours.csv' (HEADER);
