.bail on
CREATE TEMP TABLE c AS SELECT c.*,coalesce(c.tv::TIMESTAMP+f.followup_h*INTERVAL '1 hour',least(c.tv::TIMESTAMP+INTERVAL '24 hours',i.outtime,
 CASE WHEN a.deathtime IS NOT NULL THEN a.deathtime WHEN a.hospital_expire_flag=1 AND a.dischtime BETWEEN i.intime AND i.outtime THEN a.dischtime ELSE i.outtime END)) observation_end
FROM read_csv_auto('/path/to/VNERi/数据和代码/tv_extraction_mimiciv_v1.0_results/cohort_tv.csv') c
JOIN mimiciv_icu.icustays i USING(stay_id) JOIN mimiciv_hosp.admissions a ON a.hadm_id=c.hadm_id
LEFT JOIN read_csv_auto('/path/to/VNERi/数据和代码/septic_shock_mimiciv/stage11_missingness_robustness_v1/corrected/main_cohort.csv') f ON f.stay_id=c.stay_id;
CREATE TEMP TABLE s AS FROM read_parquet('/path/to/VNERi/数据和代码/sofa_correction_20261031/private/mimic_hourly_sofa_rebuilt.parquet');
CREATE TEMP TABLE selected AS
SELECT s.*,row_number() OVER(PARTITION BY stay_id ORDER BY abs(date_diff('second',c.tv::TIMESTAMP,s.endtime)),s.endtime) rn
FROM s JOIN c USING(stay_id) WHERE s.hr>=0 AND s.endtime BETWEEN c.tv::TIMESTAMP-INTERVAL '24 hours' AND c.tv::TIMESTAMP+INTERVAL '1 hour';
COPY (SELECT c.stay_id, t.noncv_observed sofa_non_cv,t.endtime sofa_time,t.n_organs sofa_observed_organs,
 CASE WHEN t.resp_n24>0 THEN t.respiration_24hours END sofa_resp,
 CASE WHEN t.coag_n24>0 THEN t.coagulation_24hours END sofa_coag,
 CASE WHEN t.liver_n24>0 THEN t.liver_24hours END sofa_liver,
 CASE WHEN t.cns_n24>0 THEN t.cns_24hours END sofa_cns,
 CASE WHEN t.renal_n24>0 THEN t.renal_24hours END sofa_renal,
 date_diff('minute',c.tv::TIMESTAMP,t.endtime) evaluation_minutes_from_tv
 FROM c LEFT JOIN selected t ON c.stay_id=t.stay_id AND t.rn=1 ORDER BY c.stay_id)
TO '/path/to/VNERi/数据和代码/sofa_correction_20261031/private/mimic_corrected_baseline_sofa.csv' (HEADER);
COPY (SELECT c.stay_id,MAX(s.sofa_24hours) sofa_full_max_24h,COUNT(s.hr) evaluated_hours
 FROM c LEFT JOIN s ON c.stay_id=s.stay_id AND s.hr>=0 AND s.endtime BETWEEN c.tv::TIMESTAMP AND c.observation_end
 GROUP BY c.stay_id ORDER BY c.stay_id)
TO '/path/to/VNERi/数据和代码/sofa_correction_20261031/private/mimic_full_sofa_max_24h.csv' (HEADER);
