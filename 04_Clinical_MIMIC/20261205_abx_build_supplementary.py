# -*- coding: utf-8 -*-
"""Build the supplementary-ready summary table of antimicrobial exposure by culture class.

Reads the paired cohort written by 20261205_abx_bilirubin_mimiciv.py and reduces it to the
three strata reported in Table S9 (culture-negative / CoNS only / definite pathogen):
N, prevalence of any antimicrobial in the 48 h before culture, prevalence of a
broad-spectrum agent, mean number of distinct agents, and mean 72 h bilirubin change.

Input : abx_exposure_paired.csv
Output: TableS_abx_exposure_by_culture_class.csv

Usage: python 20261205_abx_build_supplementary.py [input_dir]
"""
import sys, io, os
import pandas as pd
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
P = pd.read_csv(os.path.join(OUT, "abx_exposure_paired.csv"))

rows = []
for cl, lab in [("neg","Culture-negative"), ("cons","CoNS only"), ("def","Definite pathogen")]:
    g = P[P.cls == cl]
    rows.append(dict(Stratum=lab, N=len(g),
        AnyAB_pre48=round(100*g.abx_pre_any.mean(),1),
        Broad_pre48=round(100*g.abx_broad.mean(),1),
        MeanABclasses_pre48=round(g.abx_pre_n.mean(),2),
        MeanDelta72=round(g.delta72.mean(),2)))
t1 = pd.DataFrame(rows)
t1.to_csv(os.path.join(OUT, "TableS_abx_exposure_by_culture_class.csv"),
          index=False, encoding="utf-8-sig")

print(t1.to_string(index=False))
print("\nwritten:", os.path.join(OUT, "TableS_abx_exposure_by_culture_class.csv"))
print("paired cohort file:", os.path.join(OUT, "abx_exposure_paired.csv"))
