# -*- coding: utf-8 -*-
"""Hypothesis B, primary cohort (MIMIC-IV): does antimicrobial exposure explain the lower bilirubin?

Replicates the published paired cohort (1,582 pairs / 148 positive / 76 positive admissions,
-0.42 mg/dL), then attaches antimicrobial exposure from work.neo_rx and tests four predictions:

  P1  Mechanistic specificity: broad-spectrum / anti-anaerobic agents (gut-flora active)
      should lower bilirubin more than narrow agents (aminoglycosides / glycopeptides,
      minimal gut anaerobe effect). If the association is only severity confounding,
      drug class should not matter.
  P2  Dose response: more antimicrobial classes -> larger bilirubin fall.
  P3  CoNS prediction: CoNS episodes should carry less antimicrobial exposure than
      definite-pathogen episodes (matching their smaller bilirubin fall).
  P4  Negative-culture natural experiment: among culture-NEGATIVE episodes (clinically
      suspected infection, no growth), antimicrobial-exposed episodes should show a fall.

Outputs (Table S9, MIMIC-IV stratum): abx_exposure_paired.csv

Usage: python 20261205_abx_bilirubin_mimiciv.py [output_dir]
"""
import os, sys, io
import numpy as np
import pandas as pd
import psycopg2
import statsmodels.formula.api as smf

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
OUT = sys.argv[1] if len(sys.argv) > 1 else "."
os.makedirs(OUT, exist_ok=True)

con = psycopg2.connect(host="localhost", port=5432, user="postgres",
                       password="1234", dbname="mimiciv10", connect_timeout=15)

def q(sql):
    return pd.read_sql(sql, con)

# ---------- 1. cultures (exact same logic as published) ----------
cx = q("""SELECT hadm_id, charttime, spec_type_desc, org_name
          FROM work.neo_cx
          WHERE spec_class = 'blood' AND charttime IS NOT NULL
            AND hadm_id IN (SELECT hadm_id FROM work.nicu_adm WHERE in_nicu OR in_scn)""")
cx["org"] = cx.org_name.fillna("").str.strip().str.lower()
CONS = ("coagulase negative", "staphylococcus epidermidis", "staphylococcus hominis",
        "staphylococcus haemolyticus", "staphylococcus capitis", "staphylococcus warneri",
        "staphylococcus lugdunensis", "staphylococcus simulans",
        "staphylococcus saccharolyticus", "staphylococcus pettenkoferi",
        "staphylococcus pasteuri")
def is_cons(o):
    return any(k in o for k in CONS) or o in ("staphylococcus", "staph")
def classify(g):
    orgs = [o for o in g.org.unique() if o]
    if not orgs:
        return pd.Series({"positive": 0, "definite": 0})
    return pd.Series({"positive": 1, "definite": int(any(not is_cons(o) for o in orgs))})
ep = cx.groupby(["hadm_id", "charttime", "spec_type_desc"]).apply(classify).reset_index()

# ---------- 2. bilirubin ----------
bili = q("""SELECT hadm_id, charttime, valuenum AS bili, age_hours
            FROM work.neo_lab
            WHERE itemid = 50885 AND valuenum > 0 AND valuenum < 45 AND age_hours >= 0""").dropna()
bt = q("SELECT hadm_id, birth_time FROM work.nicu_adm").set_index("hadm_id").birth_time

# ---------- 3. antimicrobials (main cohort only) ----------
rx = q("""SELECT hadm_id, starttime, stoptime, drug, drug_class
          FROM work.neo_rx WHERE drug_class = 'antimicrobial'""")
rx["starttime"] = pd.to_datetime(rx["starttime"], errors="coerce")
rx["stoptime"] = pd.to_datetime(rx["stoptime"], errors="coerce")
rx = rx.dropna(subset=["starttime"])
rx["d"] = rx.drug.fillna("").str.lower().str.strip()

# drug grouping: gut-flora-active (broad / anti-anaerobic) vs narrow
BROAD = ("piperacillin", "meropenem", "imipenem", "cefotaxime", "ceftriaxone",
         "ceftazidime", "cefepime", "clindamycin", "metronidazole", "ampicillin-sulbactam",
         "ticarcillin", "cefuroxime", "cefoxitin", "ertapenem")
NARROW_AMG = ("gentamicin", "tobramycin", "amikacin", "netilmicin")
NARROW_GPOS = ("vancomycin", "oxacillin", "nafcillin", "penicillin g", "methicillin")
OTHER = ("ampicillin", "fluconazole", "acyclovir", "rifampin")

def drug_group(d):
    if any(k in d for k in BROAD): return "broad"
    if any(k in d for k in NARROW_AMG): return "amg"
    if any(k in d for k in NARROW_GPOS): return "gpos"
    if any(k in d for k in OTHER): return "other"
    return "unmapped"

rx["grp"] = rx.d.map(drug_group)
rx = rx[~rx.d.str.contains("ophth|ointment|susp|soln|eye|cream", na=False)]  # drop topical

# drop duplicate dispensing rows: one row per (hadm, drug, starttime)
rx_u = rx.drop_duplicates(["hadm_id", "d", "starttime"])
rxg = {h: g.sort_values("starttime") for h, g in rx_u.groupby("hadm_id")}

print("rx rows %d, unique admissions %d, unmapped %d"
      % (len(rx_u), rx_u.hadm_id.nunique(), int((rx_u.grp == "unmapped").sum())))
print(rx_u.grp.value_counts().to_string())

# ---------- 4. build paired episodes (exact published logic) ----------
bg = {h: g.sort_values("charttime") for h, g in bili.groupby("hadm_id")}
rows = []
for h, g in ep.groupby("hadm_id"):
    bb = bg.get(h)
    if bb is None:
        continue
    b0 = bt.get(h, pd.NaT)
    rr = rxg.get(h)
    for r in g.itertuples():
        t = r.charttime
        pre_w = bb[(bb.charttime <= t) & (bb.charttime >= t - pd.Timedelta(hours=48))]
        if pre_w.empty:
            continue
        rec = dict(hadm_id=h, t0=t, positive=int(r.positive), definite=int(r.definite),
                   pre=float(pre_w.iloc[-1].bili))
        w72 = bb[(bb.charttime >= t) & (bb.charttime <= t + pd.Timedelta(hours=72))]
        if w72.empty:
            continue
        rec["post72"] = float(w72.iloc[0].bili)
        rec["gap_h"] = (w72.iloc[0].charttime - pre_w.iloc[-1].charttime).total_seconds() / 3600
        rec["age_d"] = (t - b0).total_seconds() / 86400 if pd.notna(b0) else np.nan

        # antimicrobial exposure in the 48 h BEFORE the culture (when empirical therapy is active)
        if rr is None:
            rec["abx_pre_any"] = 0; rec["abx_pre_n"] = 0
            rec["abx_broad"] = 0; rec["abx_amg"] = 0; rec["abx_gpos"] = 0; rec["abx_other"] = 0
            rec["abx_first_h"] = np.nan
        else:
            pre_rx = rr[(rr.starttime >= t - pd.Timedelta(hours=48)) & (rr.starttime <= t)]
            rec["abx_pre_any"] = int(len(pre_rx) > 0)
            rec["abx_pre_n"] = int(pre_rx.d.nunique())
            rec["abx_broad"] = int((pre_rx.grp == "broad").any())
            rec["abx_amg"] = int((pre_rx.grp == "amg").any())
            rec["abx_gpos"] = int((pre_rx.grp == "gpos").any())
            rec["abx_other"] = int((pre_rx.grp == "other").any())
            # first antimicrobial at any time before culture
            before = rr[rr.starttime <= t]
            rec["abx_first_h"] = ((t - before.starttime.min()).total_seconds() / 3600
                                  if len(before) else np.nan)
        rows.append(rec)

P = pd.DataFrame(rows)
P["delta72"] = P.post72 - P.pre
P["cls"] = np.where(P.positive == 0, "neg", np.where(P.definite == 1, "def", "cons"))
P["abx_class"] = np.where(P.abx_broad == 1, "broad",
                   np.where(P.abx_amg == 1, "amg",
                     np.where(P.abx_gpos == 1, "gpos",
                       np.where(P.abx_pre_any == 1, "other", "none"))))

print("\n=== replication ===")
print("pairs %d | positive %d | positive admissions %d"
      % (len(P), int(P.positive.sum()), P.loc[P.positive == 1, "hadm_id"].nunique()))
r = smf.ols("delta72 ~ positive + gap_h + pre + age_d", data=P).fit(
    cov_type="cluster", cov_kwds={"groups": P.hadm_id})
ci = r.conf_int().loc["positive"]
print("replicated delta72: %+.2f (%+.2f to %+.2f) p=%.3g"
      % (r.params.positive, ci[0], ci[1], r.pvalues.positive))

print("\n=== antimicrobial exposure by culture class ===")
print(P.groupby("cls").agg(n=("delta72", "size"),
                           abx_any=("abx_pre_any", "mean"),
                           broad=("abx_broad", "mean"),
                           amg=("abx_amg", "mean"),
                           gpos=("abx_gpos", "mean"),
                           n_classes=("abx_pre_n", "mean"),
                           delta=("delta72", "mean")).round(3).to_string())

print("\n=== P1 mechanistic specificity: abx class vs delta72 (positive episodes only) ===")
pos = P[P.positive == 1].copy()
for dv in ["delta72"]:
    r = smf.ols("%s ~ C(abx_class, Treatment('amg')) + gap_h + pre + age_d" % dv,
                data=pos).fit(cov_type="cluster", cov_kwds={"groups": pos.hadm_id})
    print("  n=%d pos=%d" % (int(r.nobs), int(pos.positive.sum())))
    for k in r.params.index:
        if k.startswith("C(abx_class"):
            c = r.conf_int().loc[k]
            print("  %-34s %+.2f (%+.2f to %+.2f) p=%.3g"
                  % (k, r.params[k], c[0], c[1], r.pvalues[k]))

print("\n=== P1b: broad-spectrum yes/no, all episodes with abx ===")
abx = P[P.abx_pre_any == 1].copy()
for label, data in [("positive", abx[abx.positive == 1]), ("negative", abx[abx.positive == 0])]:
    r = smf.ols("delta72 ~ abx_broad + gap_h + pre + age_d", data=data).fit(
        cov_type="cluster", cov_kwds={"groups": data.hadm_id})
    if "abx_broad" in r.params.index:
        c = r.conf_int().loc["abx_broad"]
        print("  %-10s n=%4d broad %+.2f (%+.2f to %+.2f) p=%.3g"
              % (label, int(r.nobs), r.params.abx_broad, c[0], c[1], r.pvalues.abx_broad))

print("\n=== P2 dose response: number of antimicrobial classes (positive episodes) ===")
for term in ["abx_pre_n", "abx_pre_any"]:
    r = smf.ols("delta72 ~ %s + gap_h + pre + age_d" % term, data=pos).fit(
        cov_type="cluster", cov_kwds={"groups": pos.hadm_id})
    c = r.conf_int().loc[term]
    print("  %-14s %+.2f (%+.2f to %+.2f) p=%.3g" % (term, r.params[term], c[0], c[1], r.pvalues[term]))

print("\n=== P3 CoNS vs definite: antimicrobial exposure ===")
for cl in ["cons", "def"]:
    g = P[P.cls == cl]
    print("  %-5s n=%3d  any_abx %.3f  n_classes %.2f  broad %.3f  amg %.3f  delta %+.2f"
          % (cl, len(g), g.abx_pre_any.mean(), g.abx_pre_n.mean(),
             g.abx_broad.mean(), g.abx_amg.mean(), g.delta72.mean()))

print("\n=== P4 negative-culture natural experiment ===")
neg = P[P.positive == 0].copy()
for lab, g in [("no abx", neg[neg.abx_pre_any == 0]), ("any abx", neg[neg.abx_pre_any == 1]),
               ("broad", neg[neg.abx_broad == 1]), ("amg only", neg[(neg.abx_amg == 1) & (neg.abx_broad == 0)])]:
    print("  %-10s n=%4d  delta %+.2f  pre %.1f  age %.1f d"
          % (lab, len(g), g.delta72.mean(), g.pre.mean(), g.age_d.mean()))
r = smf.ols("delta72 ~ abx_pre_any + abx_broad + gap_h + pre + age_d", data=neg).fit(
    cov_type="cluster", cov_kwds={"groups": neg.hadm_id})
for k in ["abx_pre_any", "abx_broad"]:
    if k in r.params.index:
        c = r.conf_int().loc[k]
        print("  %-14s %+.2f (%+.2f to %+.2f) p=%.3g" % (k, r.params[k], c[0], c[1], r.pvalues[k]))

P.to_csv(os.path.join(OUT, "abx_exposure_paired.csv"), index=False, encoding="utf-8-sig")
print("\nwritten", os.path.join(OUT, "abx_exposure_paired.csv"))
con.close()
