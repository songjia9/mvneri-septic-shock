SET threads=5; SET memory_limit='4GB';
COPY (SELECT o.patientid, o.datetime AS charttime, o.variableid, o.value, o.status, c.tv_datetime::TIMESTAMP AS tv
FROM read_csv('/path/to/physionet-data/HiRID_database/hirid/raw_stage/observation_tables/csv/part-*.csv',header=true,columns={'datetime':'TIMESTAMP','entertime':'VARCHAR','patientid':'BIGINT','status':'INTEGER','stringvalue':'VARCHAR','type':'VARCHAR','value':'DOUBLE','variableid':'INTEGER'},nullstr=['','NA']) o
JOIN read_csv_auto('/path/to/VNERi/数据和代码/model4871_refresh_20261018/inputs/hirid_validation_cohort_summary_1902.csv') c USING(patientid)
WHERE o.variableid IN (200,100,120,110,600,620,610,410,7100,400,4000,8280,300,310,5685,10000400,10000450,20000700,20000900,24000836,24000548,20000110,20000600,20004100,20004300,20005110,24000523,24000585,20000400,24000519,24000658,24000835,24000866,20000500,24000520,24000833,24000867,24000439,24000521,20004200,24000567,24000605,20002600,24000330,20000300,20001200,24000524,24000732,24000485,20005100,10000100,10000200,10000300,3845,15001552) AND o.datetime >= c.tv_datetime::TIMESTAMP - INTERVAL '24 hours'
AND o.datetime < c.tv_datetime::TIMESTAMP + INTERVAL '24 hours'
AND isfinite(o.value)
) TO '/path/to/VNERi/数据和代码/table_expansion_20261031/private/hirid_observations.parquet' (FORMAT PARQUET,COMPRESSION ZSTD);
