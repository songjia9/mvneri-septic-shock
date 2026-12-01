.bail on
SET threads=4;
SET TimeZone='UTC';
SET memory_limit='4GB';
CREATE TEMP TABLE c AS
SELECT stay_id, subject_id, hadm_id, tv::TIMESTAMP AS tv,
       intime::TIMESTAMP AS intime, admittime::TIMESTAMP AS admittime
FROM read_csv_auto('../R1-M1_首24h补液及输血_v2/private/R1-M1_patient_level_4547_fluid_v2.csv.gz');
SELECT CASE WHEN count(*)=4547 AND count(DISTINCT stay_id)=4547
   AND count(intime)=4547 AND count(tv)=4547 THEN 'PASS' ELSE error('Frozen cohort mismatch') END AS cohort_check FROM c;
CREATE TEMP TABLE s AS
SELECT *, COUNT(cardiovascular) OVER
   (PARTITION BY stay_id ORDER BY hr ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) AS cv_n24
FROM read_parquet('private/source/sofa_admission_rebuilt.parquet')
WHERE stay_id IN (SELECT stay_id FROM c);
COPY (
 SELECT c.stay_id,s.endtime AS baseline_sofa_time,s.sofa_24hours AS baseline_sofa,
   s.respiration_24hours AS sofa_respiratory,s.coagulation_24hours AS sofa_coagulation,
   s.liver_24hours AS sofa_liver,s.cardiovascular_24hours AS sofa_cardiovascular,
   s.cns_24hours AS sofa_cns,s.renal_24hours AS sofa_renal,
   s.n_organs+(s.cv_n24>0)::INT AS sofa_observed_organs
 FROM c JOIN s USING (stay_id)
 WHERE s.endtime BETWEEN c.intime-INTERVAL '1 hour' AND c.intime
   AND s.n_organs+(s.cv_n24>0)::INT>0
 QUALIFY ROW_NUMBER() OVER (PARTITION BY c.stay_id ORDER BY s.endtime DESC,s.hr DESC)=1
 ORDER BY c.stay_id
) TO 'private/source/sofa_at_icu_admission.csv' (HEADER);
COPY (
 WITH a AS (
   SELECT c.stay_id, count(s.endtime) AS n_rows,
     count(s.endtime) FILTER(WHERE s.n_organs+(s.cv_n24>0)::INT>0) AS valid_rows
   FROM c LEFT JOIN s ON c.stay_id=s.stay_id
     AND s.endtime BETWEEN c.intime-INTERVAL '1 hour' AND c.intime
   GROUP BY c.stay_id
 )
 SELECT CASE WHEN valid_rows>0 THEN 'observed'
             WHEN n_rows>0 THEN 'all six components unobserved'
             ELSE 'no completed hourly assessment in window' END AS availability,
        count(*) AS n
 FROM a GROUP BY 1 ORDER BY 1
) TO 'audit/sofa_availability_reasons.csv' (HEADER);


CREATE TEMP TABLE lac AS
SELECT c.stay_id,c.tv,c.admittime,e.labevent_id,e.specimen_id,e.itemid,e.charttime,e.storetime,e.valuenum,e.valueuom
FROM c JOIN mimiciv_hosp.labevents e ON e.hadm_id=c.hadm_id AND e.subject_id=c.subject_id
WHERE e.itemid IN (50813,52442,53154) AND lower(trim(e.valueuom)) IN ('mmol/l','mmol/liter')
  AND e.valuenum>0 AND isfinite(e.valuenum)
  AND e.charttime BETWEEN c.tv-INTERVAL '6 hours' AND c.tv+INTERVAL '6 hours';
COPY (
 SELECT stay_id,itemid AS lactate_itemid, charttime AS baseline_lactate_time,
   storetime AS baseline_lactate_storetime,valuenum AS baseline_lactate,
   COUNT(*) OVER (PARTITION BY stay_id) AS lactate_valid_records_tv_pm6h
 FROM lac
 QUALIFY ROW_NUMBER() OVER (PARTITION BY stay_id ORDER BY valuenum DESC,charttime,
   CASE itemid WHEN 50813 THEN 1 WHEN 52442 THEN 2 ELSE 3 END,storetime DESC NULLS LAST,labevent_id DESC)=1
 ORDER BY stay_id
) TO 'private/source/lactate_max_tv_pm6h.csv' (HEADER);
COPY (
 SELECT stay_id,MAX(valuenum) AS max_lactate,COUNT(*) AS n_measurements,
   COUNT(*) FILTER (WHERE charttime<admittime) AS before_admin_admission,
   MIN(charttime) AS first_time, MAX(charttime) AS last_time
 FROM lac GROUP BY stay_id ORDER BY stay_id
) TO 'private/source/lactate_window_validation.csv' (HEADER);
SELECT count(*) AS eligible_lactate_records,count(DISTINCT stay_id) AS lactate_eligible_stays FROM lac;
