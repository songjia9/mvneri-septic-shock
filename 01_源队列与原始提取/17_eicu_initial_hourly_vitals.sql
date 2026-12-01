-- =====================================================================
-- SQL-02_eicu: vitals_hourly (DuckDB, eicu.db + 本地 CSV)
-- 版本: v1.0 | 2026-10-12
-- 输入: tv_eicu.csv (5,163 行, patientunitstayid 唯一)
--       vitalAperiodic.csv.gz (eicu.db 未导入,从原始压缩 CSV 只读)
-- 输出: vitals_hourly_eicu.csv — patientunitstayid, hr(0-23), dap, dap_src, n_dap_inv, n_dap_ninv, hr_med, n_hr
-- 口径: 小时 h = [tv+60h, tv+60(h+1)); DAP 取小时中位数,有创优先(vitalperiodic.systemicdiastolic),
--       无有创时用无创(vitalAperiodic.noninvasivediastolic); HR 取 vitalperiodic.heartrate 小时中位数
-- 运行: duckdb -readonly /path/to/physionet-data/eICU_2.0_database/eicu.db -f sql02_eicu_vitals_hourly_v1.sql
-- =====================================================================

-- ============ CONFIG(运行前核对路径) ============
CREATE OR REPLACE TEMP VIEW tv AS
SELECT patientunitstayid, t0_min, tv_offset, tv_drug
FROM read_csv('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv', header=true);

CREATE OR REPLACE TEMP VIEW vitala AS
SELECT * FROM read_csv('/path/to/physionet-data/eICU_2.0_database/eICU_2.0/vitalAperiodic.csv.gz', header=true);
-- ===============================================

COPY (
WITH hours AS (
  SELECT t.patientunitstayid, t.tv_offset, h.hr
  FROM tv t CROSS JOIN (SELECT UNNEST(range(0,24)) AS hr) h
),
inv AS (
  SELECT h.patientunitstayid, h.hr, v.systemicdiastolic AS dap
  FROM hours h
  JOIN vitalperiodic v ON v.patientunitstayid = h.patientunitstayid
    AND v.observationoffset >= h.tv_offset + h.hr*60
    AND v.observationoffset <  h.tv_offset + (h.hr+1)*60
  WHERE v.systemicdiastolic IS NOT NULL
),
ninv AS (
  SELECT h.patientunitstayid, h.hr, v.noninvasivediastolic AS dap
  FROM hours h
  JOIN vitala v ON v.patientunitstayid = h.patientunitstayid
    AND v.observationoffset >= h.tv_offset + h.hr*60
    AND v.observationoffset <  h.tv_offset + (h.hr+1)*60
  WHERE v.noninvasivediastolic IS NOT NULL
),
hrv AS (
  SELECT h.patientunitstayid, h.hr, v.heartrate AS hrval
  FROM hours h
  JOIN vitalperiodic v ON v.patientunitstayid = h.patientunitstayid
    AND v.observationoffset >= h.tv_offset + h.hr*60
    AND v.observationoffset <  h.tv_offset + (h.hr+1)*60
  WHERE v.heartrate IS NOT NULL
),
invh AS (SELECT patientunitstayid, hr, MEDIAN(dap) AS dap_med, COUNT(*) AS n FROM inv GROUP BY 1,2),
ninvh AS (SELECT patientunitstayid, hr, MEDIAN(dap) AS dap_med, COUNT(*) AS n FROM ninv GROUP BY 1,2),
hrh AS (SELECT patientunitstayid, hr, MEDIAN(hrval) AS hr_med, COUNT(*) AS n FROM hrv GROUP BY 1,2)
SELECT h.patientunitstayid, h.hr,
       COALESCE(i.dap_med, n.dap_med) AS dap,
       CASE WHEN i.dap_med IS NOT NULL THEN 'inv'
            WHEN n.dap_med IS NOT NULL THEN 'ninv' END AS dap_src,
       COALESCE(i.n, 0) AS n_dap_inv,
       COALESCE(n.n, 0) AS n_dap_ninv,
       hrh.hr_med AS hr_med,
       COALESCE(hrh.n, 0) AS n_hr
FROM hours h
LEFT JOIN invh i  ON i.patientunitstayid = h.patientunitstayid AND i.hr = h.hr
LEFT JOIN ninvh n ON n.patientunitstayid = h.patientunitstayid AND n.hr = h.hr
LEFT JOIN hrh     ON hrh.patientunitstayid = h.patientunitstayid AND hrh.hr = h.hr
ORDER BY h.patientunitstayid, h.hr
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/vitals_hourly.csv' (HEADER, DELIMITER ',');
