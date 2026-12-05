# -*- coding: utf-8 -*-
"""Hypothesis B, second cohort (MIMIC-III NICU): does antimicrobial exposure explain the lower bilirubin?

Rebuilds the published paired cohort (728 pairs / 65 positive / -1.07 mg/dL), attaches
antimicrobial exposure from mimiciii.prescriptions, and runs the same four predictions as
the MIMIC-IV script (P1 mechanistic specificity, P2 dose response, P3 CoNS vs definite
exposure, P4 negative-culture natural experiment), across four exposure windows around
the culture time.

Inputs are the pre-extracted MIMIC-III NICU CSVs (nicu_base.csv, nicu_cbc.csv,
nicu_culture.csv) in the analysis data directory.

Outputs (Table S9, MIMIC-III stratum): m3_abx_exposure_paired.csv

Usage: python 20261205_abx_bilirubin_mimiciii.py [data_dir] [output_dir]
  data_dir    directory holding nicu_base.csv / nicu_cbc.csv / nicu_culture.csv
  output_dir  directory for the result CSV (default: current directory)
"""
import sys, io, os
import numpy as np, pandas as pd, psycopg2
import statsmodels.formula.api as smf
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

DIR = sys.argv[1] if len(sys.argv) > 1 else r"D:\il6_hepcidin_work\03-data\MIMIC_NICU_iron"
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
os.makedirs(OUT, exist_ok=True)

base = pd.read_csv(DIR + "/nicu_base.csv", encoding="utf-8-sig", parse_dates=["dob","intime"])
base = base[base.age_days_at_icu <= 28]
lab = pd.read_csv(DIR + "/nicu_cbc.csv", encoding="utf-8-sig", parse_dates=["charttime"])
cul = pd.read_csv(DIR + "/nicu_culture.csv", encoding="utf-8-sig", parse_dates=["charttime"])

bili = lab[(lab["var"]=="bili_total")][["hadm_id","charttime","valuenum"]].dropna().sort_values("charttime")
cul = cul[cul.hadm_id.isin(base.hadm_id)]
bg = {h: g for h, g in bili.groupby("hadm_id")}

# replicate published pairing: pre <= t0 within 48h, post > t0 within 72h
rows = []
for cu in cul.itertuples():
    g = bg.get(cu.hadm_id)
    if g is None: continue
    t0 = cu.charttime
    pre = g[(g.charttime <= t0) & (g.charttime >= t0 - pd.Timedelta(hours=48))]
    post = g[(g.charttime > t0) & (g.charttime <= t0 + pd.Timedelta(hours=72))]
    if not len(pre) or not len(post): continue
    orgs = str(cu.orgs).lower()
    cons = ("coagulase negative","staphylococcus epidermidis","staphylococcus hominis",
            "staphylococcus haemolyticus","staphylococcus capitis","staphylococcus warneri",
            "staphylococcus lugdunensis","staphylococcus simulans",
            "staphylococcus saccharolyticus","staphylococcus pettenkoferi",
            "staphylococcus pasteuri","staphylococcus")
    is_cons = any(k in orgs for k in cons) or int(cu.n_org)==0
    definite = int((cu.positive==1) and (not is_cons or any(k in orgs for k in ("gram negative","gram-positive","streptoc","enteroc","pseudomon","klebsiell","escherich","candida"))))
    rows.append(dict(hadm_id=cu.hadm_id, t0=t0, positive=int(cu.positive),
                     cons=int(is_cons), definite=definite,
                     delta=post.valuenum.iloc[0]-pre.valuenum.iloc[-1],
                     pre=pre.valuenum.iloc[-1], post=post.valuenum.iloc[0],
                     gap_h=(post.charttime.iloc[0]-pre.charttime.iloc[-1]).total_seconds()/3600))
P = pd.DataFrame(rows)
print("=== replication check (MIMIC-III) ===")
print("pairs %d | positive %d | definite %d" % (len(P), int(P.positive.sum()), int(P.definite.sum())))
r = smf.ols("delta ~ positive + gap_h + pre", data=P).fit(cov_type="cluster", cov_kwds={"groups":P.hadm_id})
ci = r.conf_int().loc["positive"]
print("delta positive: %+.2f (%+.2f to %+.2f) p=%.3g" % (r.params.positive, ci[0], ci[1], r.pvalues.positive))

# ---- antimicrobials ----
c = psycopg2.connect(host="localhost", port=5432, user="postgres", password="1234",
                     dbname="mimiciii", connect_timeout=15)
ids_sql = ",".join(str(x) for x in P.hadm_id.unique().astype(int))
rx = pd.read_sql("""SELECT hadm_id, startdate, drug FROM mimiciii.prescriptions
                    WHERE hadm_id IN (%s) AND drug_type='MAIN'""" % ids_sql, c)
c.close()
rx["startdate"] = pd.to_datetime(rx.startdate, errors="coerce")
rx = rx.dropna(subset=["startdate"])
rx["d"] = rx.drug.fillna("").str.lower().str.strip()
rx = rx[~rx.d.str.contains("ophth|ointment|susp$|soln$|eye|cream|vaccine|palivizumab", na=False)]
BROAD = ("piperacillin","meropenem","imipenem","cefotaxime","ceftriaxone","ceftazidime",
         "cefepime","clindamycin","metronidazole","ampicillin-sulbactam","ticarcillin",
         "cefuroxime","cefoxitin","ertapenem")
AMG = ("gentamicin","tobramycin","amikacin","netilmicin")
GPOS = ("vancomycin","oxacillin","nafcillin","penicillin g","methicillin")
OTHER = ("ampicillin","fluconazole","acyclovir","rifampin")
def grp(d):
    if any(k in d for k in BROAD): return "broad"
    if any(k in d for k in AMG): return "amg"
    if any(k in d for k in GPOS): return "gpos"
    if any(k in d for k in OTHER): return "other"
    return "unmapped"
rx["grp"] = rx.d.map(grp)
rx["broad"] = (rx.grp=="broad").astype(int)
rx_u = rx.drop_duplicates(["hadm_id","d","startdate"])
rxg = {h: g.sort_values("startdate") for h, g in rx_u.groupby("hadm_id")}
# rename consistently so the window loop can use .starttime
for h in rxg:
    rxg[h] = rxg[h].rename(columns={"startdate":"starttime"})

WINDOWS = {"pre48":(-48,0), "pre48_post24":(-48,24), "pre48_post72":(-48,72), "post72":(0,72)}
for wname,(a,b) in WINDOWS.items():
    any_, broad_, n_ = [], [], []
    for r in P.itertuples():
        rr = rxg.get(r.hadm_id)
        if rr is None:
            any_.append(0); broad_.append(0); n_.append(0); continue
        w = rr[(rr.starttime >= r.t0 + pd.Timedelta(hours=a)) &
               (rr.starttime <= r.t0 + pd.Timedelta(hours=b))]
        any_.append(int(len(w)>0)); broad_.append(int(w.broad.any())); n_.append(int(w.d.nunique()))
    P[f"{wname}_any"]=any_; P[f"{wname}_broad"]=broad_; P[f"{wname}_n"]=n_

P["cls"] = np.where(P.positive==0,"neg",np.where(P.definite==1,"def","cons"))
print("\n=== exposure by class (pre48) ===")
for cl in ["neg","cons","def"]:
    g = P[P.cls==cl]
    print("  %-5s n=%3d any %.3f broad %.3f classes %.2f delta %+.2f"
          % (cl, len(g), g.pre48_any.mean(), g.pre48_broad.mean(), g.pre48_n.mean(), g.delta.mean()))

print("\n=== P1 mechanistic specificity: broad vs amg in positive episodes ===")
pos = P[P.positive==1].copy()
pos["abx_class"] = np.where(pos.pre48_broad==1,"broad",
                     np.where(pos.pre48_any==1,"other","none"))
for term in ["pre48_broad","pre48_any","pre48_n"]:
    r = smf.ols(f"delta ~ {term} + gap_h + pre", data=pos).fit(
        cov_type="cluster", cov_kwds={"groups":pos.hadm_id})
    c = r.conf_int().loc[term]
    print("  %-14s %+.2f (%+.2f to %+.2f) p=%.3g" % (term, r.params[term], c[0], c[1], r.pvalues[term]))

print("\n=== P2/P4 all windows: exposure effect on delta ===")
for w in WINDOWS:
    for term in [f"{w}_any", f"{w}_broad", f"{w}_n"]:
        for lab_, data in [("pos",P[P.positive==1]),("neg",P[P.positive==0])]:
            r = smf.ols(f"delta ~ {term} + gap_h + pre", data=data).fit(
                cov_type="cluster", cov_kwds={"groups":data.hadm_id})
            c = r.conf_int().loc[term]
            print("  %-16s %-4s %+.2f (%+.2f to %+.2f) p=%.3g" % (term,lab_,r.params[term],c[0],c[1],r.pvalues[term]))

print("\n=== attenuation of culture effect ===")
r0 = smf.ols("delta ~ positive + gap_h + pre", data=P).fit(cov_type="cluster",cov_kwds={"groups":P.hadm_id})
for w in WINDOWS:
    r1 = smf.ols(f"delta ~ positive + {w}_any + gap_h + pre", data=P).fit(cov_type="cluster",cov_kwds={"groups":P.hadm_id})
    print("  %-16s %+.3f -> %+.3f (change %+.1f%%)" % (w,r0.params.positive,r1.params.positive,
          100*(r1.params.positive-r0.params.positive)/abs(r0.params.positive)))

P.to_csv(os.path.join(OUT, "m3_abx_exposure_paired.csv"), index=False, encoding="utf-8-sig")
print("\nwritten", os.path.join(OUT, "m3_abx_exposure_paired.csv"))
