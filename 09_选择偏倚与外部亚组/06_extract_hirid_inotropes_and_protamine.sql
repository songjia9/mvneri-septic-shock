
SET threads=4;
SET preserve_insertion_order=false;
CREATE TEMP TABLE c AS SELECT s.patientid,CAST(s.tv_datetime AS TIMESTAMP) AS tv,
 CAST(g.admissiontime AS TIMESTAMP) AS admit
FROM read_csv_auto('数据和代码/hirid_q4_v1_3_results/hirid_q4_shock_cohort.csv') s JOIN read_csv_auto('/path/to/physionet-data/HiRID_database/hirid/reference/general_table.csv') g USING(patientid)
JOIN read_csv_auto('修改_1/R1-M2_三库统一有效在药窗_LCMM/private/HiRID_cohort.csv') f ON f.id=s.patientid;
COPY (
SELECT p.patientid,p.pharmaid,p.infusionid,p.givenat,p.givendose,p.cumulativedose,p.recordstatus,p.route,
       epoch(p.givenat-c.tv) AS sec,epoch(p.givenat-c.admit) AS admit_sec
FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/pharma_records/csv/part-*.csv',header=true,auto_detect=false,
 columns={'patientid':'BIGINT','pharmaid':'BIGINT','givenat':'TIMESTAMP','enteredentryat':'TIMESTAMP','givendose':'DOUBLE',
 'cumulativedose':'DOUBLE','fluidamount_calc':'DOUBLE','cumulfluidamount_calc':'DOUBLE','doseunit':'BIGINT','route':'VARCHAR',
 'infusionid':'BIGINT','typeid':'BIGINT','subtypeid':'BIGINT','recordstatus':'BIGINT'}) p JOIN c USING(patientid)
WHERE (p.pharmaid IN (426,1000441) AND p.givenat BETWEEN c.tv-INTERVAL '1h' AND c.tv+INTERVAL '24h')
 OR (p.pharmaid=1000494 AND p.givenat BETWEEN c.admit-INTERVAL '6h' AND c.admit+INTERVAL '6h'
     AND c.tv BETWEEN c.admit-INTERVAL '6h' AND c.admit+INTERVAL '24h')
) TO '修改_1/B1-2_选择偏倚与中心聚类_20261128/private/hirid_inotrope_protamine.csv' (HEADER);
