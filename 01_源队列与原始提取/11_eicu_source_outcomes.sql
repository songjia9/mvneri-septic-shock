-- Discharge status and offsets for the 1,652 locatable shock ICU admissions.
-- Offsets are minutes relative to admission to the selected ICU.
COPY (
  SELECT i.*,
         p.age, p.gender,
         p.unitdischargestatus, p.unitdischargeoffset,
         p.hospitaldischargestatus, p.hospitaldischargeoffset,
         CASE WHEN p.unitdischargestatus = 'Expired' THEN 1
              WHEN p.unitdischargestatus = 'Alive' THEN 0 END AS icu_death,
         CASE WHEN p.hospitaldischargestatus = 'Expired' THEN 1
              WHEN p.hospitaldischargestatus = 'Alive' THEN 0 END AS hospital_death,
         CASE WHEN i.tv_offset + 1440 >= 0
                    AND p.unitdischargeoffset > i.tv_offset + 1440
              THEN 1 ELSE 0 END AS landmark_in_icu,
         CASE WHEN p.hospitaldischargeoffset < p.unitdischargeoffset
              THEN 1 ELSE 0 END AS hospital_time_conflict
  FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv') i
  JOIN patient p USING (patientunitstayid)
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/outcomes_index.csv' (HEADER, DELIMITER ',');
