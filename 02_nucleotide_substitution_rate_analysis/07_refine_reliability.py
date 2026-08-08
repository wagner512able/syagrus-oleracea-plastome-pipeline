#!/usr/bin/env python3
"""
07_refine_reliability.py

Correction of the reliability criterion of the Ka/Ks master table.

The original criterion (script 03) only required Ks >= 0.001. A further inspection
showed that, in 22 of the 45 rows previously marked as reliable, the Ka (dN) value
is EXACTLY 0.0000 -- that is, no non-synonymous substitution was observed in that
gene/species pair, and the codeml optimizer returned the lower bound for omega (0.001)
instead of a real estimate. This omega value is an optimization boundary artifact, not
a maximum likelihood estimate with direct biological meaning.

New "reliable" criterion:
  YES       -> Ks >= 0.001 AND Ka > 0 (neither Ka nor Ks at boundary; omega is a genuine ML estimate)
  KA_ZERO   -> Ks >= 0.001 but Ka == 0 (no non-synonymous substitution observed;
               indicates strong purifying selection, but the numerical value of omega=0.001
               is just the optimizer's lower bound, should not be reported as a point estimate)
  NO        -> Ks < 0.001 (saturation/near-zero, omega undefined/unstable)
  REVIEW    -> Ks > 3 (possible saturation of synonymous sites)
"""

import pandas as pd
from pathlib import Path

RESULTS_DIR = Path("/home/claude/kaks/results")
master = pd.read_csv(RESULTS_DIR / "master_table_kaks.csv")

def classify(row):
    if row["Ks_dS"] == "" or pd.isna(row["Ks_dS"]):
        return row["reliable"], row["obs"]
    ks = row["Ks_dS"]
    ka = row["Ka_dN"]
    if ks < 0.001:
        return "NO", "Ks < 0.001 (saturation/near-zero) — Ka/Ks numerically unstable"
    if ks > 3:
        return "REVIEW", "Ks very high — possible saturation of synonymous substitutions"
    if ka == 0:
        return "KA_ZERO", "Ka = 0 (no non-synonymous substitution observed); omega=0.001 is optimizer lower bound, not ML estimate — report as 'no non-synonymous subst. detected', not as a point Ka/Ks value"
    return "YES", ""

new_conf, new_obs = [], []
for _, row in master.iterrows():
    c, o = classify(row)
    new_conf.append(c)
    new_obs.append(o)

master["reliable"] = new_conf
master["obs"] = new_obs

master.to_csv(RESULTS_DIR / "master_table_kaks.csv", index=False)

# rewrite CSVs per pair too
per_pair_dir = RESULTS_DIR / "per_pair"
for (sp1, sp2), sub in master.groupby(["species1", "species2"]):
    sub.drop(columns=["species1", "species2"]).to_csv(
        per_pair_dir / f"KaKs_{sp1}_vs_{sp2}.csv", index=False)

print(master["reliable"].value_counts())
print(f"\nGenes with at least 1 YES comparison (truly reliable):")
truly = master[master["reliable"] == "YES"]
print(sorted(truly["gene"].unique()))
print(f"Total: {truly['gene'].nunique()} genes, {len(truly)} pairwise comparisons")
