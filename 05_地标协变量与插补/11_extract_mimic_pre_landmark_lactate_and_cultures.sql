.bail on
SET threads=4;
CREATE TEMP TABLE cohort AS
SELECT c.stay_id, c.hadm_id, c.tv::TIMESTAMP AS tv, c.t0::TIMESTAMP AS t0
FROM read_csv_auto('数据和代码/septic_shock_mimiciv/fluid_heterogeneity_v1_1/inputs/cohort_times.csv') c
SEMI JOIN read_csv_auto('修改_1/R1-M2_三库统一有效在药窗_LCMM/V8对齐图表/private/Figure_3_4/MIMIC_landmark.csv') m
USING (stay_id);

COPY (
    SELECT c.stay_id, bg.charttime AS lactate_time, bg.lactate AS lactate_pre_tv
    FROM cohort c
    JOIN mimiciv_derived.bg bg ON bg.hadm_id = c.hadm_id
    WHERE bg.lactate IS NOT NULL
      AND bg.charttime >= c.tv - INTERVAL '24 hours'
      AND bg.charttime < c.tv
    QUALIFY row_number() OVER (
        PARTITION BY c.stay_id ORDER BY bg.charttime DESC, bg.specimen, bg.lactate
    ) = 1
) TO '修改_1/V14_地标前协变量修正_20261128/private/mimic_strict_pre_tv.csv' (HEADER);

COPY (
    SELECT c.stay_id, m.charttime AS charttime, m.storetime AS storetime,
           m.spec_type_desc AS specimen, m.microevent_id AS microevent_id
    FROM cohort c
    JOIN mimiciv_hosp.microbiologyevents m ON m.hadm_id = c.hadm_id
    WHERE m.org_name IS NOT NULL
      AND m.charttime BETWEEN c.t0 - INTERVAL '24 hours' AND c.t0 + INTERVAL '48 hours'
      AND m.charttime <= c.tv + INTERVAL '24 hours'
      AND m.storetime <= c.tv + INTERVAL '24 hours'
    QUALIFY row_number() OVER (
        PARTITION BY c.stay_id ORDER BY m.charttime, m.microevent_id
    ) = 1
) TO '修改_1/V14_地标前协变量修正_20261128/private/mimic_culture_at_landmark.csv' (HEADER);
