SET threads=4;
CREATE TEMP TABLE c AS
SELECT stay_id,tv,intime,outtime,icu_death_time,least(tv+interval '24h',outtime,coalesce(icu_death_time,outtime)) obs_end
FROM read_csv_auto('数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/icu_times.csv') a
JOIN read_csv_auto('数据和代码/model4871_refresh_20261018/inputs/posterior_ng6_4871.csv') b USING(stay_id);
COPY (SELECT ce.stay_id,epoch(ce.charttime-c.tv) AS sec,ce.itemid,ce.valuenum
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id)
WHERE ce.itemid IN (220045,220051,225310,220180) AND ce.charttime>=c.tv
AND ce.charttime<c.obs_end AND ce.valuenum IS NOT NULL)
TO '修改_1/R1-M2_mVNERi三库重算/private/mimic_vitals.csv' (HEADER);
COPY (SELECT ce.stay_id,epoch(ce.charttime-c.tv) AS sec,trim(lower(ce.value)) AS v
FROM mimiciv_icu.chartevents ce JOIN c USING(stay_id)
WHERE ce.itemid IN (223758,228687) AND ce.charttime>=c.intime AND ce.charttime<c.obs_end AND ce.value IS NOT NULL)
TO '修改_1/R1-M2_mVNERi三库重算/private/mimic_code.csv' (HEADER);
