# -*- coding: utf-8 -*-
"""Sensitivity: widen the antimicrobial exposure window to include starts after the culture.

Reuses the paired cohort saved by 20261205_abx_bilirubin_mimiciv.py, re-pulls the
antimicrobial prescriptions and recomputes exposure in four windows relative to the
culture time:
  pre48            -48 h to 0
  pre48_post24     -48 h to +24 h
  pre48_post72     -48 h to +72 h
  post72             0 h to +72 h
Empirical therapy is often started just after the culture is drawn, so the narrow
pre-culture window may miss exposure; this script checks whether that changes the
conclusion.

Input : abx_exposure_paired.csv (from 20261205_abx_bilirubin_mimiciv.py)
Output: printed tables only (no file)

Usage: python 20261205_abx_window_sensitivity.py [input_dir]
"""
import sys, io, os
import numpy as np, pandas as pd, psycopg2
import statsmodels.formula.api as smf
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
P = pd.read_csv(os.path.join(OUT, "abx_exposure_paired.csv"))
P["t0"] = pd.to_datetime(P["t0"])

con = psycopg2.connect(host="localhost", port=5432, user="postgres",
                       password="1234", dbname="mimiciv10", connect_timeout=15)
rx = pd.read_sql("""SELECT hadm_id, starttime, drug FROM work.neo_rx
                    WHERE drug_class='antimicrobial'""", con)
con.close()
rx["starttime"] = pd.to_datetime(rx.starttime, errors="coerce")
rx = rx.dropna(subset=["starttime"])
rx["d"] = rx.drug.fillna("").str.lower().str.strip()
rx = rx[~rx.d.str.contains("ophth|ointment|susp|soln|eye|cream", na=False)]
BROAD = ("piperacillin","meropenem","imipenem","cefotaxime","ceftriaxone","ceftazidime",
         "cefepime","clindamycin","metronidazole","ampicillin-sulbactam","ticarcillin",
         "cefuroxime","cefoxitin","ertapenem")
rx["broad"] = rx.d.map(lambda d: int(any(k in d for k in BROAD)))
rx_u = rx.drop_duplicates(["hadm_id","d","starttime"])
rxg = {h: g.sort_values("starttime") for h, g in rx_u.groupby("hadm_id")}

# exposure windows relative to culture time t
WINDOWS = {
    "pre48":   (-48,   0),
    "pre48_post24": (-48, 24),
    "pre48_post72": (-48, 72),
    "post72":  (   0, 72),
}
res = []
for wname, (a, b) in WINDOWS.items():
    vals_any, vals_broad, vals_n = [], [], []
    for r in P.itertuples():
        rr = rxg.get(r.hadm_id)
        if rr is None:
            vals_any.append(0); vals_broad.append(0); vals_n.append(0); continue
        w = rr[(rr.starttime >= r.t0 + pd.Timedelta(hours=a)) &
               (rr.starttime <= r.t0 + pd.Timedelta(hours=b))]
        vals_any.append(int(len(w)>0)); vals_broad.append(int(w.broad.any()))
        vals_n.append(int(w.d.nunique()))
    P[f"{wname}_any"] = vals_any
    P[f"{wname}_broad"] = vals_broad
    P[f"{wname}_n"] = vals_n

print("=== exposure prevalence by window and culture class ===")
for w in WINDOWS:
    print(f" -- {w} --")
    for cl in ["neg","cons","def"]:
        g = P[P.cls==cl]
        print("   %-5s n=%4d any %.3f broad %.3f n_classes %.2f"
              % (cl, len(g), g[f"{w}_any"].mean(), g[f"{w}_broad"].mean(), g[f"{w}_n"].mean()))

print("\n=== effect of antimicrobial exposure on delta72 (adjusted) ===")
for w in WINDOWS:
    for term in [f"{w}_any", f"{w}_broad", f"{w}_n"]:
        for label, data in [("pos", P[P.positive==1]), ("neg", P[P.positive==0])]:
            r = smf.ols(f"delta72 ~ {term} + gap_h + pre + age_d", data=data).fit(
                cov_type="cluster", cov_kwds={"groups": data.hadm_id})
            c = r.conf_int().loc[term]
            print("  %-16s %-4s %+.2f (%+.2f to %+.2f) p=%.3g"
                  % (term, label, r.params[term], c[0], c[1], r.pvalues[term]))

# KEY: does adding antimicrobial exposure attenuate the positive-culture coefficient?
print("\n=== does adding antimicrobial exposure attenuate the culture effect? ===")
for w in WINDOWS:
    r0 = smf.ols("delta72 ~ positive + gap_h + pre + age_d", data=P).fit(
        cov_type="cluster", cov_kwds={"groups": P.hadm_id})
    r1 = smf.ols(f"delta72 ~ positive + {w}_any + gap_h + pre + age_d", data=P).fit(
        cov_type="cluster", cov_kwds={"groups": P.hadm_id})
    print("  %-16s unadj %+.3f -> adj %+.3f (change %+.1f%%)"
          % (w, r0.params.positive, r1.params.positive,
             100*(r1.params.positive-r0.params.positive)/abs(r0.params.positive)))
