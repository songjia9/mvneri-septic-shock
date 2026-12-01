SET threads=6;
SET preserve_insertion_order=false;
CREATE TEMP TABLE cohort AS
SELECT p.patientid, CAST(p.tv_datetime AS TIMESTAMP) + INTERVAL '24 hours' AS landmark
FROM read_csv_auto('数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv') p
JOIN read_csv_auto('修改_1/R1-M2_三库统一有效在药窗_LCMM/private/HiRID_posterior.csv') f ON f.id=p.patientid;

COPY (
  SELECT o.patientid, min(epoch(o.datetime-c.landmark)) AS first_seconds_after_landmark
  FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv',
       auto_detect=false, header=true, columns={'datetime':'TIMESTAMP','entertime':'VARCHAR','patientid':'BIGINT',
       'status':'BIGINT','stringvalue':'VARCHAR','type':'VARCHAR','value':'DOUBLE','variableid':'INTEGER'}) o
  JOIN cohort c USING(patientid)
  WHERE o.datetime>=c.landmark AND (o.status & 34)=0
    AND ((o.variableid=200 AND o.value BETWEEN 30 AND 200) OR (o.variableid IN (120,620) AND o.value BETWEEN 20 AND 120))
  GROUP BY o.patientid
) TO '修改_1/R1-M2_HiRID尺度与近似地标/private/post_landmark_monitoring.csv' (HEADER);
