SET threads=6;
SET preserve_insertion_order=false;
CREATE TEMP TABLE cohort AS
SELECT p.id, cast(t.tv_datetime AS TIMESTAMP) AS tv, cast(t.tv_datetime AS TIMESTAMP)+INTERVAL '24 hours' AS stop_time
FROM read_csv_auto('../../private/HiRID_posterior.csv') p
JOIN read_csv_auto('../../../../数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv') t ON p.id=t.patientid;

COPY (
 WITH raw AS (
  SELECT c.id,o.pharmaid,o.infusionid,o.givenat,o.givendose,c.tv,c.stop_time,
         lag(o.givenat) OVER (PARTITION BY c.id,o.pharmaid,o.infusionid ORDER BY o.givenat) AS prior
  FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv',header=true,auto_detect=false,
       columns={'patientid':'BIGINT','pharmaid':'INTEGER','givenat':'TIMESTAMP','enteredentryat':'VARCHAR',
       'givendose':'DOUBLE','cumulativedose':'DOUBLE','fluidamount_calc':'VARCHAR','cumulfluidamount_calc':'VARCHAR',
       'doseunit':'VARCHAR','route':'VARCHAR','infusionid':'BIGINT','typeid':'VARCHAR','subtypeid':'VARCHAR','recordstatus':'INTEGER'}) o
  JOIN cohort c ON c.id=o.patientid
  WHERE o.pharmaid IN (426,1000441) AND (o.recordstatus & 34)=0 AND o.infusionid>0
  AND o.route IN ('cv-inf','iv-inf') AND o.givenat>=c.tv-INTERVAL '24 hours' AND o.givenat<c.stop_time+INTERVAL '24 hours'
 ), positive AS (
  SELECT DISTINCT id,pharmaid FROM raw
  WHERE givendose>0 AND (givenat>=tv AND givenat<stop_time OR prior<stop_time AND givenat>tv AND givenat>prior
        AND givenat-prior<=INTERVAL '24 hours')
 )
 SELECT c.id, CAST(count(*) FILTER (WHERE p.pharmaid=426)>0 AS INTEGER) dob,
              CAST(count(*) FILTER (WHERE p.pharmaid=1000441)>0 AS INTEGER) mil
 FROM cohort c LEFT JOIN positive p USING(id) GROUP BY c.id
) TO 'private/hirid_drugs.csv' (HEADER);

COPY (
 SELECT c.id, o.value AS rhythm, lower(trim(o.stringvalue)) AS text_value, count(*) AS observations
 FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv',
      auto_detect=false,header=true,columns={'datetime':'TIMESTAMP','entertime':'VARCHAR','patientid':'BIGINT','status':'BIGINT',
      'stringvalue':'VARCHAR','type':'VARCHAR','value':'DOUBLE','variableid':'INTEGER'}) o
 JOIN cohort c ON c.id=o.patientid
 WHERE o.variableid=15001166 AND (o.status & 34)=0 AND o.datetime>=c.tv AND o.datetime<c.stop_time
 AND (o.value IS NOT NULL OR nullif(trim(o.stringvalue),'') IS NOT NULL)
 GROUP BY c.id, o.value, text_value
) TO 'private/hirid_rhythm.csv' (HEADER);
