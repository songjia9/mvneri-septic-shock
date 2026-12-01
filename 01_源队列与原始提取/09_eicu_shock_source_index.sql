-- Select the 2,235 locatable people from the accepted 2,237-person cohort.
-- Original and lactate-boundary cases retain their first observed positive
-- infusion as tv. I/O-only cases use their first positive I/O observation.
ATTACH '/path/to/local-home/Documents/Codex/2026-10-14/bang/outputs/eicu_sepsis_shock_results_72h_20261015/extraction.duckdb' AS src (READ_ONLY);
ATTACH '/path/to/local-home/Documents/Codex/2026-10-14/bang/work/shock72_deep_audit/audit.duckdb' AS audit (READ_ONLY);

COPY (
WITH cohort AS (
  SELECT uniquepid,cast(shock_icu_id AS BIGINT) patientunitstayid,
    cast(shock_hospital_stay_id AS BIGINT) patienthealthsystemstayid,
    cast(shock_associated_sepsis_t0_min AS DOUBLE) t0_min,
    cast(shock_first_vaso_ever_min AS DOUBLE) tv_offset,
    cast(shock_tv_min AS DOUBLE) old_shock_window_tv,
    shock_order_status,shock_inclusion_basis,
    CASE WHEN shock_inclusion_basis='added_io_positive_305' THEN 'io_observation'
         ELSE 'positive_infusion' END tv_basis
  FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/source_shock_2237.csv')
  WHERE shock_icu_id IS NOT NULL AND shock_first_vaso_ever_min IS NOT NULL
), first_records AS (
  SELECT c.patientunitstayid,upper(CASE o.drug
    WHEN 'norepinephrine' THEN 'NE' WHEN 'epinephrine' THEN 'EPI'
    WHEN 'dopamine' THEN 'DOP' WHEN 'phenylephrine' THEN 'PHE'
    WHEN 'vasopressin' THEN 'VASO' ELSE o.drug END) drug_label
  FROM cohort c JOIN src.vaso_observations o
    ON o.patientunitstayid=c.patientunitstayid AND o.obs_min=c.tv_offset
   AND o.positive AND o.drug<>'dobutamine'
  WHERE c.tv_basis='positive_infusion'
  UNION ALL
  SELECT c.patientunitstayid,upper(CASE i.drug
    WHEN 'norepinephrine' THEN 'NE' WHEN 'epinephrine' THEN 'EPI'
    WHEN 'dopamine' THEN 'DOP' WHEN 'phenylephrine' THEN 'PHE'
    WHEN 'vasopressin' THEN 'VASO' ELSE i.drug END) drug_label
  FROM cohort c JOIN audit.intake_audit i
    ON i.patientunitstayid=c.patientunitstayid AND i.obs_min=c.tv_offset
   AND i.is_intake AND i.is_positive AND i.valid_time
  WHERE c.tv_basis='io_observation'
), first_drug AS (
  SELECT patientunitstayid,
    string_agg(DISTINCT drug_label,'+' ORDER BY drug_label) tv_drug,
    count(DISTINCT drug_label) tv_n_drugs
  FROM first_records GROUP BY 1
), ranked_icu AS (
  SELECT patientunitstayid,
    row_number() OVER (PARTITION BY patienthealthsystemstayid
      ORDER BY try_cast(hospitaladmitoffset AS DOUBLE) DESC NULLS LAST,
               patientunitstayid) icu_sequence_in_hospitalization
  FROM src.raw.patient
)
SELECT c.*,f.tv_drug,f.tv_n_drugs,r.icu_sequence_in_hospitalization
FROM cohort c JOIN first_drug f USING(patientunitstayid)
JOIN ranked_icu r USING(patientunitstayid)
ORDER BY c.patientunitstayid
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv'
  (HEADER,DELIMITER ',');
