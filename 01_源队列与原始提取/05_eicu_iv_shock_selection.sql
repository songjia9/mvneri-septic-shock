-- eICU septic-shock cohort selection after eicu_sepsis3_shock_v2_iv.sql.
-- Main: one patient (uniquepid), earliest ascertainable SHOCK hospitalization,
--       first ICU unit stay in that hospitalization; exclude patients whose
--       earliest shock year has >1 qualifying shock hospitalization because
--       eICU cannot order hospital stays within the same year.
--       Earlier non-shock hospitalizations do not exclude a patient.
-- Sensitivity: every qualifying shock hospitalization, first ICU unit stay.
-- ICU ordering is computed over ALL patient rows before applying shock status.
-- Source DB is read-only. Run with duckdb :memory: -f <this file>.

ATTACH '/path/to/physionet-data/eICU_2.0_database/eicu.db' AS eicu (READ_ONLY);

CREATE TEMP TABLE ranked_icu AS
SELECT p.patientunitstayid, p.patienthealthsystemstayid, p.uniquepid,
       p.hospitaldischargeyear, p.hospitaladmitoffset,
       ROW_NUMBER() OVER (
         PARTITION BY p.patienthealthsystemstayid
         ORDER BY p.hospitaladmitoffset DESC NULLS LAST, p.patientunitstayid
       ) AS icu_sequence_in_hospitalization
FROM eicu.patient p;

CREATE TEMP TABLE shock_first_icu_per_hospitalization AS
SELECT x.*, r.uniquepid, r.hospitaldischargeyear, r.hospitaladmitoffset,
       r.icu_sequence_in_hospitalization
FROM read_csv_auto(
  '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_sepsis_shock_v2_iv.csv'
) x
JOIN ranked_icu r USING (patientunitstayid)
WHERE r.icu_sequence_in_hospitalization = 1
  AND x.septic_shock = 1
  AND x.patienthealthsystemstayid = r.patienthealthsystemstayid;

CREATE TEMP TABLE shock_selection AS
WITH first_shock_year AS (
  SELECT uniquepid, MIN(hospitaldischargeyear) AS earliest_shock_year
  FROM shock_first_icu_per_hospitalization
  GROUP BY uniquepid
), first_year_n AS (
  SELECT s.uniquepid, COUNT(*) AS n_shock_hospitalizations_in_earliest_year
  FROM shock_first_icu_per_hospitalization s
  JOIN first_shock_year f USING (uniquepid)
  WHERE s.hospitaldischargeyear = f.earliest_shock_year
  GROUP BY s.uniquepid
)
SELECT s.*, f.earliest_shock_year,
       n.n_shock_hospitalizations_in_earliest_year,
       CASE
         WHEN s.hospitaldischargeyear > f.earliest_shock_year
           THEN 'later_shock_hospitalization'
         WHEN n.n_shock_hospitalizations_in_earliest_year > 1
           THEN 'ambiguous_same_earliest_year'
         ELSE 'main_ascertainable_first_shock_hospitalization'
       END AS selection_status
FROM shock_first_icu_per_hospitalization s
JOIN first_shock_year f USING (uniquepid)
JOIN first_year_n n USING (uniquepid);

COPY (SELECT * FROM shock_selection ORDER BY uniquepid, hospitaldischargeyear, patienthealthsystemstayid)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_shock_sensitivity_first_icu_per_hospitalization_v2_iv.csv'
(HEADER, DELIMITER ',');

COPY (SELECT * FROM shock_selection
      WHERE selection_status = 'main_ascertainable_first_shock_hospitalization'
      ORDER BY uniquepid)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_shock_main_first_patient_v2_iv.csv'
(HEADER, DELIMITER ',');

COPY (SELECT * FROM shock_selection
      WHERE selection_status = 'ambiguous_same_earliest_year'
      ORDER BY uniquepid, patienthealthsystemstayid)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_shock_ambiguous_same_year_v2_iv.csv'
(HEADER, DELIMITER ',');

COPY (
  SELECT selection_status,
         COUNT(*) AS n_stays,
         COUNT(DISTINCT patienthealthsystemstayid) AS n_hospitalizations,
         COUNT(DISTINCT uniquepid) AS n_patients
  FROM shock_selection GROUP BY selection_status
  UNION ALL
  SELECT 'sensitivity_all_first_icu', COUNT(*),
         COUNT(DISTINCT patienthealthsystemstayid), COUNT(DISTINCT uniquepid)
  FROM shock_selection
  UNION ALL
  SELECT 'main_patient_unique', COUNT(*),
         COUNT(DISTINCT patienthealthsystemstayid), COUNT(DISTINCT uniquepid)
  FROM shock_selection
  WHERE selection_status = 'main_ascertainable_first_shock_hospitalization'
)
TO '/path/to/VNERi/数据和代码/eicu_external_validation/results/eicu_shock_cohort_selection_audit_v2_iv.csv'
(HEADER, DELIMITER ',');
