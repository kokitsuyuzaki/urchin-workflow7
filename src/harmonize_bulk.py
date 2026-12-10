#!/usr/bin/env python3
"""Rename bulk genes to the Seurat feature names ("_" -> "-").

Seurat replaces "_" with "-" in feature names, so genes such as Hp-Hypp_0001
did not match the reference and were dropped by omnideconv (~40 % of genes).
Usage: python3 src/harmonize_bulk.py in_bulk.csv out_bulk.csv
"""
import sys

import pandas as pd

infile, outfile = sys.argv[1], sys.argv[2]
bulk = pd.read_csv(infile, index_col=0)
new = bulk.index.str.replace("_", "-", regex=False)
assert not new.duplicated().any(), "duplicated gene names after harmonization"
print(f"{(new != bulk.index).sum()} of {len(new)} genes renamed")
bulk.index = new
bulk.to_csv(outfile)
