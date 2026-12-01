SET threads=5;
SET preserve_insertion_order=false;
CREATE TEMP TABLE hc AS
 SELECT patientid,cast(tv_datetime AS timestamp) tv
 FROM read_csv_auto('数据和代码/hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv');
COPY (SELECT o.patientid,epoch(o.datetime-c.tv) AS sec,
 o.variableid AS item,o.value AS val
 FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv',
 auto_detect=false,header=true,columns={'datetime':'TIMESTAMP','entertime':'VARCHAR','patientid':'BIGINT','status':'BIGINT',
 'stringvalue':'VARCHAR','type':'VARCHAR','value':'DOUBLE','variableid':'INTEGER'}) o
 JOIN hc c USING(patientid) WHERE o.variableid IN (120,620,200)
 AND (o.status & 34)=0 AND o.value IS NOT NULL
 AND o.datetime>=c.tv AND o.datetime<c.tv+INTERVAL '24h')
TO '修改_1/R1-M2_三库新版入选/private/hirid_vitals.csv' (HEADER);
