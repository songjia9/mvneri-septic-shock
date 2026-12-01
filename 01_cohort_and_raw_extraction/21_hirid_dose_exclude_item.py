#!/usr/bin/env python3
"""Versioned Q2 primary-analysis rerun excluding the uncertain NE 1000462."""

from pathlib import Path

import q2_hirid_dose_rates_v1_corrected as extractor

root = Path("/path/to/VNERi/数据和代码")
assert extractor.PRESSORS.pop("1000462") == ("NE", "ug")
extractor.TV_CSV = root / "hirid_q1_v1_3_exclude_1000462/hirid_q1_tv.csv"
extractor.OUT_DIR = root / "hirid_q2_v1_3_exclude_1000462"
extractor.OUT_RATES = extractor.OUT_DIR / "hirid_q2_pressor_rates.csv"
extractor.OUT_EXTREMES = extractor.OUT_DIR / "hirid_q2_extreme_rates.csv"

if __name__ == "__main__":
    extractor.main()
