-- Sustained positive vasopressor activity >=12 h within tv..tv+24 h.
-- Positive intervals across drug types are unioned; gaps <=60 min are merged.
-- Source vaso_activity uses charted positive state until the next update.
ATTACH '/path/to/local-home/Documents/Codex/2026-10-14/bang/outputs/eicu_sepsis_shock_results_72h_20261015/extraction.duckdb' AS source_db (READ_ONLY);
COPY (
WITH ix AS (
  SELECT patientunitstayid,tv_offset FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv')
), clips AS (
  SELECT i.patientunitstayid,
         greatest(a.start_min,i.tv_offset) start_min,
         least(a.end_min,i.tv_offset+1440) end_min
  FROM ix i JOIN source_db.vaso_activity a USING(patientunitstayid)
  WHERE a.end_min>=i.tv_offset AND a.start_min<i.tv_offset+1440
), positive_intervals AS (
  SELECT * FROM clips WHERE end_min>=start_min
), sorted AS (
  SELECT *, max(end_min) OVER(PARTITION BY patientunitstayid ORDER BY start_min,end_min
                            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING) prior_max_end
  FROM positive_intervals
), boundaries AS (
  SELECT *, CASE WHEN prior_max_end IS NULL OR start_min>prior_max_end+60 THEN 1 ELSE 0 END new_episode
  FROM sorted
), numbered AS (
  SELECT *, sum(new_episode) OVER(PARTITION BY patientunitstayid ORDER BY start_min,end_min
                                   ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW) episode
  FROM boundaries
), episodes AS (
  SELECT patientunitstayid,episode,min(start_min) start_min,max(end_min) end_min
  FROM numbered GROUP BY 1,2
), summary AS (
  SELECT patientunitstayid,max(end_min-start_min) longest_pressor_episode_min,
         max(CASE WHEN end_min-start_min>=720 THEN 1 ELSE 0 END) sustained_12h
  FROM episodes GROUP BY 1
)
SELECT i.patientunitstayid,coalesce(s.longest_pressor_episode_min,0) longest_pressor_episode_min,
       coalesce(s.sustained_12h,0) sustained_12h
FROM ix i LEFT JOIN summary s USING(patientunitstayid)
ORDER BY i.patientunitstayid
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/sustained_pressor_infusion.csv' (HEADER, DELIMITER ',');
