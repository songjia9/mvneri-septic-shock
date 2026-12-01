SET threads=2;
COPY (WITH c AS (
 SELECT patientid,cast(tv_datetime AS timestamp) tv FROM read_csv_auto('数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv'))
 SELECT o.patientid,pharmaid,infusionid,givenat,recordstatus,givendose,cumulativedose
 FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv',header=true,
 auto_detect=false,columns={'patientid':'BIGINT','pharmaid':'INTEGER','givenat':'TIMESTAMP','enteredentryat':'VARCHAR',
 'givendose':'DOUBLE','cumulativedose':'DOUBLE','fluidamount_calc':'VARCHAR','cumulfluidamount_calc':'VARCHAR',
 'doseunit':'VARCHAR','route':'VARCHAR','infusionid':'BIGINT','typeid':'VARCHAR','subtypeid':'VARCHAR','recordstatus':'INTEGER'}) o
 JOIN c USING(patientid) WHERE pharmaid IN (1000656,1000657,1000649,1000650,112,113)
 AND (recordstatus & 34)=0 AND infusionid>0
 AND givenat BETWEEN c.tv-INTERVAL '24h' AND c.tv+INTERVAL '48h')
TO '修改_1/R1-M2_输注时长配对审核/private/hirid_pharma.csv' (HEADER);
