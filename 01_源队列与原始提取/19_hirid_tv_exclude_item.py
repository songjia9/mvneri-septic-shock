#!/usr/bin/env python3
"""Versioned Q1 primary-analysis rerun after the 1000462 dose audit.

Reuses the reviewed v1.2 extractor; changes only the pressor ID whitelist and
output location. The original results are retained for sensitivity analysis.
"""

from pathlib import Path

import q1_hirid_tv_v1_corrected as extractor

assert extractor.PRESSORS.pop("1000462") == "NE"
extractor.OUT_DIR = Path("/path/to/VNERi/数据和代码/hirid_q1_v1_3_exclude_1000462")

if __name__ == "__main__":
    extractor.main()
