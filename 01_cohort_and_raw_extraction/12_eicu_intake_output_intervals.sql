-- Exploratory I/O-derived vasopressor interval rates for 304 I/O-only stays.
-- Current charted volume / elapsed time from the preceding same-drug entry.
-- The endpoint volume is assigned retrospectively to that interval. The first
-- record has no calculable interval. Intervals >8h and intervals after a
-- charted zero are not bridged. Actual IV bag concentration is preferred;
-- otherwise use the previously specified standard-bag assumptions.
-- The source eICU database is opened read-only.

COPY (
WITH cohort AS (
  SELECT patientunitstayid,tv_offset
  FROM read_csv_auto('/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/index_raw.csv')
  WHERE shock_inclusion_basis='added_io_positive_305'
), raw AS (
  SELECT i.intakeoutputid,i.patientunitstayid,i.intakeoutputoffset obs_min,
    i.celllabel,i.cellvaluenumeric volume_ml,
    CASE
      WHEN lower(i.celllabel) LIKE '%norepinephrine%'
        OR lower(i.celllabel) LIKE '%noradrenalin%'
        OR lower(i.celllabel) LIKE '%levophed%' THEN 'NE'
      WHEN lower(i.celllabel) LIKE '%epinephrine%'
        OR lower(i.celllabel) LIKE '%adrenalin%' THEN 'EPI'
      WHEN lower(i.celllabel) LIKE '%dopamine%' THEN 'DOP'
      WHEN lower(i.celllabel) LIKE '%phenylephrine%'
        OR lower(i.celllabel) LIKE '%neosynephrine%' THEN 'PHE'
      WHEN lower(i.celllabel) LIKE '%vasopressin%' THEN 'VASO'
    END drug
  FROM intakeOutput i JOIN cohort c USING(patientunitstayid)
  JOIN patient p USING(patientunitstayid)
  WHERE contains(lower(i.cellpath),'|intake (ml)|')
    AND i.intakeoutputoffset>=c.tv_offset
    AND i.intakeoutputoffset<c.tv_offset+1440
    AND i.intakeoutputoffset<=p.unitdischargeoffset
    AND (p.hospitaladmitoffset IS NULL OR i.intakeoutputoffset>=p.hospitaladmitoffset)
    AND i.cellvaluenumeric>=0
), charted AS (
  SELECT patientunitstayid,drug,obs_min,sum(volume_ml) volume_ml,
    count(*) source_rows,
    string_agg(cast(intakeoutputid AS VARCHAR),';' ORDER BY intakeoutputid) source_ids
  FROM raw WHERE drug IS NOT NULL GROUP BY 1,2,3
), intervals AS (
  SELECT *,lag(obs_min) OVER (PARTITION BY patientunitstayid,drug ORDER BY obs_min) start_min,
    lag(volume_ml) OVER (PARTITION BY patientunitstayid,drug ORDER BY obs_min) prior_volume_ml
  FROM charted
), med AS (
  SELECT m.patientunitstayid,m.medicationid,m.drugname,m.dosage,
    m.drugstartoffset,m.drugstopoffset,
    CASE
      WHEN lower(m.drugname) LIKE '%norepinephrine%'
        OR lower(m.drugname) LIKE '%noradrenalin%'
        OR lower(m.drugname) LIKE '%levophed%' THEN 'NE'
      WHEN lower(m.drugname) LIKE '%epinephrine%'
        OR lower(m.drugname) LIKE '%adrenalin%' THEN 'EPI'
      WHEN lower(m.drugname) LIKE '%dopamine%' THEN 'DOP'
      WHEN lower(m.drugname) LIKE '%phenylephrine%'
        OR lower(m.drugname) LIKE '%neosynephrine%' THEN 'PHE'
      WHEN lower(m.drugname) LIKE '%vasopressin%' THEN 'VASO'
    END drug,
    try_cast(regexp_extract(lower(coalesce(m.drugname,'')||' '||coalesce(m.dosage,'')),
      '([0-9]+(?:\.[0-9]+)?)\s*mg\s*/\s*([0-9]+(?:\.[0-9]+)?)\s*ml',1) AS DOUBLE) bag_mg,
    try_cast(regexp_extract(lower(coalesce(m.drugname,'')||' '||coalesce(m.dosage,'')),
      '([0-9]+(?:\.[0-9]+)?)\s*units?\s*/\s*([0-9]+(?:\.[0-9]+)?)\s*ml',1) AS DOUBLE) bag_units,
    coalesce(
      try_cast(regexp_extract(lower(coalesce(m.drugname,'')||' '||coalesce(m.dosage,'')),
        '([0-9]+(?:\.[0-9]+)?)\s*mg\s*/\s*([0-9]+(?:\.[0-9]+)?)\s*ml',2) AS DOUBLE),
      try_cast(regexp_extract(lower(coalesce(m.drugname,'')||' '||coalesce(m.dosage,'')),
        '([0-9]+(?:\.[0-9]+)?)\s*units?\s*/\s*([0-9]+(?:\.[0-9]+)?)\s*ml',2) AS DOUBLE)
    ) bag_ml
  FROM medication m JOIN cohort c USING(patientunitstayid)
  WHERE m.drugordercancelled IS FALSE
    AND regexp_matches(lower(trim(coalesce(m.routeadmin,''))),'^(iv|intraven)')
), matched AS (
  SELECT i.patientunitstayid,i.drug,i.obs_min,
    count(DISTINCT CASE WHEN m.bag_ml>=50 AND
      ((i.drug='VASO' AND m.bag_units>0) OR (i.drug<>'VASO' AND m.bag_mg>0))
      THEN concat(coalesce(cast(m.bag_mg AS VARCHAR),cast(m.bag_units AS VARCHAR)),
                  '/',cast(m.bag_ml AS VARCHAR)) END) n_concentrations,
    arg_max(m.medicationid,m.drugstartoffset) medicationid,
    arg_max(m.bag_mg,m.drugstartoffset) bag_mg,
    arg_max(m.bag_units,m.drugstartoffset) bag_units,
    arg_max(m.bag_ml,m.drugstartoffset) bag_ml
  FROM intervals i LEFT JOIN med m
    ON m.patientunitstayid=i.patientunitstayid AND m.drug=i.drug
   AND m.drugstartoffset<=i.start_min AND m.drugstopoffset>=i.obs_min
   AND m.bag_ml>=50
   AND ((i.drug='VASO' AND m.bag_units>0) OR (i.drug<>'VASO' AND m.bag_mg>0))
  GROUP BY 1,2,3
), prepared AS (
  SELECT i.*,i.obs_min-i.start_min dt_min,
    p.unitdischargeoffset,
    coalesce(nullif(p.admissionweight,0),nullif(p.dischargeweight,0),80) weight_kg,
    CASE WHEN p.admissionweight>0 THEN 'admission'
         WHEN p.dischargeweight>0 THEN 'discharge' ELSE 'default_80kg' END weight_source,
    m.n_concentrations,m.medicationid,m.bag_mg,m.bag_units,m.bag_ml,
    CASE i.drug WHEN 'NE' THEN 16 WHEN 'EPI' THEN 16
      WHEN 'DOP' THEN 1600 WHEN 'PHE' THEN 100 END default_mcg_ml,
    CASE WHEN i.drug='VASO' THEN 0.2 END default_units_ml
  FROM intervals i JOIN patient p USING(patientunitstayid)
  LEFT JOIN matched m ON i.patientunitstayid=m.patientunitstayid
    AND i.drug=m.drug AND i.obs_min=m.obs_min
), classified AS (
  SELECT *,CASE
    WHEN start_min IS NULL THEN 'first_no_interval'
    WHEN dt_min<=0 THEN 'nonpositive_interval'
    WHEN dt_min<15 THEN 'gap_lt_15m'
    WHEN dt_min>480 THEN 'gap_gt_8h'
    WHEN prior_volume_ml=0 THEN 'after_charted_zero'
    WHEN volume_ml=0 THEN 'charted_zero'
    WHEN weight_kg NOT BETWEEN 30 AND 300 THEN 'invalid_weight'
    WHEN n_concentrations>1 THEN 'conflicting_bags'
    WHEN n_concentrations=1 THEN 'explicit_bag'
    ELSE 'default_bag' END dose_source
  FROM prepared
)
SELECT patientunitstayid,drug,start_min,obs_min end_min,dt_min,volume_ml,
  source_rows,source_ids,prior_volume_ml,weight_kg,weight_source,
  medicationid,bag_mg,bag_units,bag_ml,n_concentrations,
  default_mcg_ml,default_units_ml,dose_source,
  CASE WHEN dose_source IN ('explicit_bag','default_bag') AND drug<>'VASO'
    THEN volume_ml/dt_min *
      (CASE WHEN dose_source='explicit_bag' THEN bag_mg*1000/bag_ml
            ELSE default_mcg_ml END)/weight_kg
       WHEN dose_source IN ('explicit_bag','default_bag') AND drug='VASO'
    THEN volume_ml/dt_min *
      (CASE WHEN dose_source='explicit_bag' THEN bag_units/bag_ml
            ELSE default_units_ml END)
  END rate_std
FROM classified ORDER BY patientunitstayid,drug,obs_min
) TO '/path/to/VNERi/数据和代码/eicu_external_validation/orders_2237_shock72_io_external_ng6/io_rate_intervals.csv'
  (HEADER,DELIMITER ',');
