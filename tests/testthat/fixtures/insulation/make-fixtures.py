"""Writes contacts.tsv and pymisha.tsv of this directory: random cis contacts of the example database
(chr1, chr2; none on chrX) and the insulation PyMisha's gtrack_2d_gen_insu_track computes from them and
from the database's rects_track. Run with a copy of the example database (inst/testdb.tar.gz):

    python make-fixtures.py <copy of trackdb/test>
"""
import os
import sys

import numpy as np
import pandas as pd
import pymisha as pm

HERE = os.path.dirname(os.path.abspath(__file__))
CASES = [
    ("contacts", ["contacts"], 20000, 1000),
    ("contacts_rects", ["contacts", "rects_track"], 15000, 2000),
    ("rects", ["rects_track"], 25000, 500),
]
RES = 3000

rng = np.random.default_rng(60427)
rows = []
for chrom, size, n in (("chr1", 500000, 1200), ("chr2", 300000, 500)):
    x = rng.integers(0, size, n)
    y = np.clip(x + rng.normal(0, 12000, n).astype(int), 0, size - 1)
    value = np.where(rng.random(n) < 0.7, 1, rng.random(n).round(2) * 5)
    rows.append(pd.DataFrame({"chrom1": chrom, "start1": x, "end1": x + 1, "chrom2": chrom,
                              "start2": y, "end2": y + 1, "value": value}))
contacts = os.path.join(HERE, "contacts.tsv")
pd.concat(rows).to_csv(contacts, sep="\t", index=False)

pm.gdb_init(sys.argv[1])
pm.gtrack_2d_import_contacts("contacts", "", contacts)
out = pm.giterator_intervals(intervals=pm.gintervals_all(), iterator=RES)[["chrom", "start", "end"]]
for name, tracks, scale, min_diag_d in CASES:
    pm.gtrack_2d_gen_insu_track(tracks, scale, RES, min_diag_d, new_track="insu")
    out[name] = pm.gextract("insu", pm.gintervals_all(), iterator=RES)["insu"].to_numpy()
    pm.gtrack_rm("insu", force=True)
out.to_csv(os.path.join(HERE, "pymisha.tsv"), sep="\t", index=False, na_rep="NaN", float_format="%.9g")
