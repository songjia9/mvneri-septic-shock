.bail on
SET threads=4;
SET TimeZone='UTC';
CREATE TEMP TABLE lm AS FROM read_csv_auto('inputs/analysis_base.csv');
CREATE TEMP TABLE ev AS SELECT c.stay_id,c.tv,c.subject_id AS cohort_subject,c.hadm_id AS target_hadm,c.admittime,c.hosp_endtime,e.*
FROM lm c JOIN mimiciv_hosp.emar e ON e.subject_id=c.subject_id AND (e.hadm_id=c.hadm_id OR e.hadm_id IS NULL)
WHERE e.charttime>=c.tv AND e.charttime<=greatest(c.hosp_endtime,c.icu_endtime) AND e.charttime<=c.tv+INTERVAL '48 hours';
COPY (SELECT stay_id,charttime,event_txt,medication,emar_id FROM ev WHERE hadm_id=target_hadm)
 TO 'inputs/all_emar_first48_coverage.csv.gz' (HEADER,COMPRESSION GZIP);
CREATE TEMP TABLE detail AS SELECT d.* FROM mimiciv_hosp.emar_detail d SEMI JOIN ev USING(subject_id,emar_id,emar_seq);
CREATE TEMP TABLE rx AS SELECT p.hadm_id,p.subject_id,p.pharmacy_id,
 string_agg(DISTINCT nullif(upper(trim(route)),''),';' ORDER BY nullif(upper(trim(route)),'')) prescription_routes
 FROM mimiciv_hosp.prescriptions p SEMI JOIN ev USING(pharmacy_id) GROUP BY ALL;
CREATE TEMP TABLE full_details AS
SELECT e.*,d.* EXCLUDE(subject_id,emar_id,emar_seq,pharmacy_id),p.hadm_id AS pharmacy_hadm,p.route AS pharmacy_route,p.medication AS pharmacy_medication,r.prescription_routes,
 (e.hadm_id=e.target_hadm OR (e.hadm_id IS NULL AND p.hadm_id=e.target_hadm AND e.charttime>=e.admittime AND e.charttime<e.hosp_endtime)) IS TRUE AS link_confirmed
 FROM ev e LEFT JOIN detail d USING(subject_id,emar_id,emar_seq)
 LEFT JOIN mimiciv_hosp.pharmacy p ON p.subject_id=e.subject_id AND p.pharmacy_id=e.pharmacy_id
 LEFT JOIN rx r ON r.subject_id=e.subject_id AND r.pharmacy_id=e.pharmacy_id AND r.hadm_id=e.target_hadm;
CREATE TEMP TABLE matched AS SELECT DISTINCT stay_id,emar_id,emar_seq FROM full_details WHERE
 regexp_matches(lower(concat_ws(' ',medication,product_description,product_description_other,CASE WHEN pharmacy_hadm=target_hadm THEN pharmacy_medication END)),'hydrocortis|methylprednis|dexameth|prednis|cortisone|betameth|solu.?cortef|solu.?medrol|decadron|cortef|triamcinol|celestone|kenalog|medrol|deltasone|prednicort');
COPY (SELECT * FROM full_details SEMI JOIN matched USING(stay_id,emar_id,emar_seq) ORDER BY stay_id,charttime,emar_id)
 TO 'inputs/raw_administration_details.csv.gz' (HEADER,COMPRESSION GZIP);
COPY (SELECT count(*) AS detail_rows,count(DISTINCT emar_id) AS events,count(DISTINCT stay_id) AS patients
 FROM full_details SEMI JOIN matched USING(stay_id,emar_id,emar_seq)) TO 'audit/raw_source_check.csv' (HEADER);
