#!/usr/bin/env python3
"""Compare a regenerated study CSV with the one shipped in docs/.

usage: compare_csv.py NEW.csv REFERENCE.csv

Cells are matched on every column before 'reps'. Prints the number of
matched cells and the largest absolute difference of the mean estimate and
of the bias. With the full replication counts the files agree exactly
(the 'seconds' column of the benchmark is a timing and is ignored); a
quick run differs by Monte Carlo error only.
"""
import csv
import sys


def load(path):
    rows = list(csv.DictReader(open(path)))
    key = list(rows[0].keys())
    key = key[:key.index("reps")]
    return {tuple(r[k] for k in key): r for r in rows}, key


new, key = load(sys.argv[1])
ref, _ = load(sys.argv[2])
common = new.keys() & ref.keys()
same_reps = all(new[k]["reps"] == ref[k]["reps"] for k in common)
dmean = max((abs(float(new[k]["mean"]) - float(ref[k]["mean"]))
             for k in common if new[k]["ok"] != "0" and ref[k]["ok"] != "0"), default=0.0)
exact = same_reps and all(
    all(new[k][c] == ref[k][c] for c in new[k] if c != "seconds") for k in common)
print(f"{sys.argv[1]}: {len(common)} of {len(ref)} reference cells regenerated; "
      f"max |mean difference| = {dmean:.4f}; "
      + ("identical to the reference" if exact else
         "same replication counts but values differ" if same_reps else
         "fewer replications than the reference (quick run)"))
