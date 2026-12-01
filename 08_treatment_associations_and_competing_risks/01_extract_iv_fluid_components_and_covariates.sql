.bail on
SET threads=4;
SET memory_limit='4GB';
CREATE TEMP TABLE cohort AS
SELECT f.stay_id, f.subject_id, f.hadm_id, f.class,
       f.tv::TIMESTAMP tv, f.landmark_time::TIMESTAMP landmark_time,
       f.intime::TIMESTAMP intime, f.outtime::TIMESTAMP outtime, f.admittime::TIMESTAMP admittime, f.age,
       f.gender, f.charlson AS charlson_v8, ch.charlson_comorbidity_index AS charlson,
       f.baseline_lactate AS baseline_lactate_v8, f.map_mmhg AS baseline_map_v8,
       f.icu_death, f.icu_time_days
FROM read_csv_auto('../../数据和代码/treatment_response_exploration_20261104/run_v0_2/inputs/landmark_frozen.csv') f
LEFT JOIN mimiciv_derived.charlson ch USING (hadm_id);
SELECT CASE WHEN count(*)=4547 AND count(DISTINCT stay_id)=4547 AND
   count(*) FILTER (WHERE landmark_time=tv+INTERVAL '24 hours' AND outtime>=landmark_time)=4547
   AND sum(icu_death)=1123 THEN 1 ELSE error('Frozen cohort assertion failed') END AS cohort_ok
FROM cohort;
COPY (SELECT * FROM cohort ORDER BY stay_id) TO 'private/source/cohort.csv' (HEADER);

-- Retain non-fluid rows for same bag / order linkage.
COPY (
 SELECT c.stay_id, e.itemid, d.label, d.category AS dictionary_category,
        e.starttime, e.endtime, e.storetime, e.amount,e.amountuom,e.rate,e.rateuom,
        e.orderid,e.linkorderid,e.ordercategoryname,e.secondaryordercategoryname,
        e.ordercomponenttypedescription,e.ordercategorydescription,e.statusdescription
 FROM cohort c JOIN mimiciv_icu.inputevents e USING (stay_id)
 LEFT JOIN mimiciv_icu.d_items d USING (itemid)
 WHERE e.starttime<c.landmark_time AND e.endtime>=c.tv-INTERVAL '6 hours'
) TO 'private/source/inputevents.csv.gz' (HEADER, COMPRESSION GZIP);

CREATE TEMP TABLE sofa AS
SELECT *, COUNT(cardiovascular) OVER
   (PARTITION BY stay_id ORDER BY hr ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) cv_n24
FROM read_parquet('../../数据和代码/sofa_correction_20261031/private/mimic_hourly_sofa_rebuilt.parquet')
WHERE stay_id IN (SELECT stay_id FROM cohort);
COPY (
 SELECT c.stay_id, s.endtime AS baseline_sofa_time, s.sofa_24hours AS baseline_sofa,
   s.respiration_24hours AS sofa_respiratory,s.coagulation_24hours AS sofa_coagulation,
   s.liver_24hours AS sofa_liver,s.cardiovascular_24hours AS sofa_cardiovascular,
   s.cns_24hours AS sofa_cns,s.renal_24hours AS sofa_renal,
   s.n_organs+(s.cv_n24>0)::INT AS sofa_observed_organs
 FROM cohort c JOIN sofa s USING (stay_id)
 WHERE s.hr>=0 AND s.endtime BETWEEN c.tv-INTERVAL '24 hours' AND c.tv
   AND s.n_organs+(s.cv_n24>0)::INT>0
 QUALIFY row_number() OVER (PARTITION BY c.stay_id ORDER BY s.endtime DESC,s.hr DESC)=1
) TO 'private/source/sofa.csv' (HEADER);
COPY (
 SELECT f.stay_id, f.baseline_sofa_full AS baseline_sofa_v8, f.sofa_time AS baseline_sofa_time_v8
 FROM read_csv_auto('../../数据和代码/treatment_response_exploration_20261104/run_v0_2/inputs/baseline_sofa_full.csv') f
 SEMI JOIN cohort c USING(stay_id)
) TO 'private/source/sofa_v8.csv' (HEADER);

COPY (
 SELECT c.stay_id, e.itemid AS lactate_itemid,e.charttime AS baseline_lactate_time,
   e.storetime AS baseline_lactate_storetime,e.valuenum AS baseline_lactate
 FROM cohort c JOIN mimiciv_hosp.labevents e ON e.hadm_id=c.hadm_id AND e.subject_id=c.subject_id
 WHERE e.itemid IN (50813,52442,53154)
   AND lower(trim(e.valueuom)) IN ('mmol/l','mmol/liter')
   AND e.valuenum>0 AND isfinite(e.valuenum)
   AND e.charttime BETWEEN greatest(c.tv-INTERVAL '24 hours',c.admittime) AND c.tv
 QUALIFY row_number() OVER (PARTITION BY c.stay_id ORDER BY e.charttime DESC,
   CASE e.itemid WHEN 50813 THEN 1 WHEN 52442 THEN 2 ELSE 3 END,e.storetime DESC NULLS LAST,e.labevent_id DESC)=1
) TO 'private/source/lactate.csv' (HEADER);

COPY (
 SELECT c.stay_id, v.charttime AS baseline_map_time,
   CASE WHEN v.mbp BETWEEN 20 AND 200 THEN v.mbp ELSE v.mbp_ni END AS baseline_map,
   CASE WHEN v.mbp BETWEEN 20 AND 200 THEN 'invasive' ELSE 'noninvasive' END AS baseline_map_source
 FROM cohort c JOIN mimiciv_derived.vitalsign v USING (stay_id)
 WHERE v.charttime BETWEEN c.tv-INTERVAL '24 hours' AND c.tv
   AND (v.mbp BETWEEN 20 AND 200 OR v.mbp_ni BETWEEN 20 AND 200)
 QUALIFY row_number() OVER (PARTITION BY c.stay_id ORDER BY v.charttime DESC,
   CASE WHEN v.mbp BETWEEN 20 AND 200 THEN 0 ELSE 1 END)=1
) TO 'private/source/map.csv' (HEADER);

COPY (
 WITH x AS (
 SELECT c.stay_id,e.itemid AS weight_itemid,e.charttime AS weight_time,e.storetime AS weight_storetime,
   e.valuenum AS weight_value,e.valueuom AS weight_unit,
   CASE
     WHEN (e.itemid=226531 AND (e.valueuom IS NULL OR lower(trim(e.valueuom)) IN ('','lb','lbs','lbs.','pounds','none')))
          OR lower(trim(e.valueuom)) IN ('lb','lbs','lbs.','pounds')
          THEN e.valuenum*0.45359237
     WHEN lower(trim(e.valueuom)) IN ('kg','kgs','kilograms') OR
          (e.itemid IN (226512,224639) AND (e.valueuom IS NULL OR trim(e.valueuom)=''))
          THEN e.valuenum END AS weight_kg
 FROM cohort c JOIN mimiciv_icu.chartevents e USING(stay_id)
 WHERE e.itemid IN (226512,224639,226531) AND e.charttime<=c.tv AND e.valuenum IS NOT NULL
 )
 SELECT * FROM x WHERE weight_kg>=20 AND weight_kg<=300 AND isfinite(weight_kg)
 QUALIFY row_number() OVER (PARTITION BY stay_id ORDER BY weight_time DESC,
   CASE WHEN weight_itemid IN (224639,226512) THEN 0 ELSE 1 END,
   weight_storetime DESC NULLS LAST,weight_itemid,weight_kg)=1
) TO 'private/source/weight.csv' (HEADER);

COPY (
 SELECT c.stay_id, p.itemid,d.label,p.starttime,p.endtime,p.storetime,p.value,p.statusdescription
 FROM cohort c JOIN mimiciv_icu.procedureevents p USING(stay_id)
 JOIN mimiciv_icu.d_items d USING(itemid)
 WHERE p.starttime<c.landmark_time
   AND p.itemid IN (225441,225802,225803,225805,225809,225955)
) TO 'private/source/rrt_procedures.csv' (HEADER);

COPY (
 SELECT DISTINCT c.stay_id,r.charttime,r.dialysis_type,r.dialysis_active,'derived_rrt' AS source
 FROM cohort c JOIN mimiciv_derived.rrt r USING (stay_id)
 WHERE r.charttime<c.landmark_time
 UNION
 SELECT DISTINCT c.stay_id,r.charttime,coalesce(r.crrt_mode,'CRRT'),r.system_active,'crrt_system_active' AS source
 FROM cohort c JOIN mimiciv_derived.crrt r USING(stay_id)
 WHERE r.charttime<c.landmark_time AND r.system_active=1
) TO 'private/source/rrt_chart.csv' (HEADER);

-- Search the complete run-specific occurrence list rather than inheriting broad V8 fluid categories.
COPY (
 SELECT itemid,label,category FROM mimiciv_icu.d_items WHERE linksto='inputevents'
 ORDER BY itemid
) TO 'private/source/input_dictionary_all.csv' (HEADER);

SELECT 'Read-only extraction finished' AS status;
