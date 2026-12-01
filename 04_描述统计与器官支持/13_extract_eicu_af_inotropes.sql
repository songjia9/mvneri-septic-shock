SET threads=4;
CREATE TEMP TABLE cohort AS
SELECT id, tv_offset AS tv, least(tv_offset+1440,unitdischargeoffset) AS stop_min
FROM read_csv_auto('../../private/eICU_posterior.csv') p
JOIN read_csv_auto('../../../../数据和代码/model4871_refresh_20261018/eicu/trajectory_eligible.csv') t ON p.id=t.patientunitstayid;

COPY (
 SELECT c.id, lower(trim(n.nursingchartcelltypevalname)) AS concept, lower(trim(n.nursingchartvalue)) AS rhythm, count(*) AS observations
 FROM cohort c JOIN nurseCharting n ON n.patientunitstayid=c.id
 WHERE n.nursingchartoffset>=c.tv AND n.nursingchartoffset<c.stop_min AND nullif(trim(n.nursingchartvalue),'') IS NOT NULL
 AND (regexp_matches(lower(n.nursingchartcelltypevalname), 'rhythm|ecg interpretation')
      OR regexp_matches(lower(n.nursingchartcelltypevallabel), 'cardiac rhythm|heart rhythm|ecg rhythm'))
 GROUP BY c.id, concept, rhythm
) TO 'private/eicu_rhythm.csv' (HEADER);

COPY (
 SELECT c.id,
        CASE WHEN count(d.diagnosisoffset)=0 THEN NULL
             ELSE CAST(count(*) FILTER (WHERE regexp_matches(lower(coalesce(d.diagnosisstring,'')),'atrial fibrillation')
               OR regexp_matches(coalesce(d.icd9code,''),'(^|[,[:space:]])427[.]31($|[,[:space:]])')
               OR regexp_matches(upper(coalesce(d.icd9code,'')),'(^|[,[:space:]])I48[.](0|11|19|2|20|21|91)($|[,[:space:]])'))>0 AS INTEGER)
        END AS af
 FROM cohort c LEFT JOIN diagnosis d ON d.patientunitstayid=c.id AND d.diagnosisoffset>=c.tv AND d.diagnosisoffset<c.stop_min
 GROUP BY c.id
) TO 'private/eicu_diagnosis_af.csv' (HEADER);

COPY (
 WITH inf AS (
   SELECT c.id, count(*) AS records,
          bool_or(regexp_matches(lower(i.drugname),'dobutamin|dobutrex') AND positive) AS dob,
          bool_or(regexp_matches(lower(i.drugname),'milrinon|primacor|corotrop') AND positive) AS mil
   FROM cohort c JOIN infusionDrug i
   ON i.patientunitstayid=c.id AND i.infusionoffset>=c.tv AND i.infusionoffset<c.stop_min
   CROSS JOIN LATERAL (SELECT NOT regexp_matches(lower(coalesce(i.drugrate,'')),'stop|off|hold|discontin')
      AND (try_cast(i.drugrate AS DOUBLE)>0 OR i.infusionrate>0)
      AND NOT coalesce(try_cast(i.drugrate AS DOUBLE)=0 OR i.infusionrate=0,false) AS positive)
   GROUP BY c.id
 ), io AS (
   SELECT c.id, bool_or(regexp_matches(lower(i.celllabel),'dobutamin|dobutrex')) AS dob,
                bool_or(regexp_matches(lower(i.celllabel),'milrinon|primacor|corotrop')) AS mil
   FROM cohort c JOIN intakeOutput i ON i.patientunitstayid=c.id AND i.intakeoutputoffset>=c.tv AND i.intakeoutputoffset<c.stop_min
   WHERE lower(i.cellpath) LIKE '%|intake (ml)|%' AND i.cellvaluenumeric>0
   AND regexp_matches(lower(i.celllabel),'dobutamin|dobutrex|milrinon|primacor|corotrop')
   GROUP BY c.id
 )
 SELECT c.id, CASE WHEN inf.dob IS TRUE OR io.dob IS TRUE THEN 1 WHEN inf.records>0 THEN 0 END AS dob,
              CASE WHEN inf.mil IS TRUE OR io.mil IS TRUE THEN 1 WHEN inf.records>0 THEN 0 END AS mil
 FROM cohort c LEFT JOIN inf USING(id) LEFT JOIN io USING(id)
) TO 'private/eicu_drugs.csv' (HEADER);
