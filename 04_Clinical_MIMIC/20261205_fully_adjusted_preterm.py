# -*- coding: utf-8 -*-
"""Fully adjusted primary MIMIC-IV model (Table S10).

Model = age at measurement + APR-DRG birth-weight band + APR-DRG severity of illness
+ APR-DRG risk of mortality + preterm ICD-9 765.x proxy, with standard errors clustered
by admission. Reuses the exact published cohort logic of
20261016_aprdrg_severity_sensitivity.py.

No numeric gestational age exists in MIMIC-IV, so d_preterm is an ICD-9 765.x proxy for
short gestation / low birth weight and is a proxy only; residual confounding by maturity
cannot be excluded.

Outputs: fully_adjusted_model.csv

Usage: python 20261205_fully_adjusted_preterm.py [output_csv]
"""
import sys, os, warnings
sys.stdout.reconfigure(encoding="utf-8")
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, psycopg2
import statsmodels.formula.api as smf

DB = dict(host="localhost", port=5432, user="postgres", password="1234", dbname="mimiciv10")
OUT = sys.argv[1] if len(sys.argv) > 1 else "fully_adjusted_model.csv"
APR_BW_CODES = ["593","602","607","612","614","621","622","625","626","633","634","639","640"]
BW_ORDER = {c: i+1 for i,c in enumerate(APR_BW_CODES)}
SYSTEMIC_ROUTES = ("IV","IM","PO","PO/NG","NG","PO/OG","OG","SC","SUBCUT","IV DRIP","IV BOLUS","PIV","IVPCA","PB","IV/PO","ID")

con = psycopg2.connect(**DB); con.autocommit = True
q = lambda s: pd.read_sql(s, con)

adm = q("SELECT hadm_id, subject_id FROM work.nicu_adm WHERE in_nicu OR in_scn")
bili = q("""SELECT hadm_id, valuenum AS bili, age_hours FROM work.neo_lab
            WHERE itemid=50885 AND valuenum>0 AND valuenum<45 AND age_hours IS NOT NULL""")
bili["age_hours"]=pd.to_numeric(bili.age_hours,errors="coerce")
bili["bili"]=pd.to_numeric(bili.bili,errors="coerce")
bili=bili.dropna(subset=["age_hours","bili"])
bili=bili[(bili.age_hours>=0)&(bili.age_hours<=336)]

pos=set(q("""SELECT DISTINCT hadm_id FROM work.neo_cx
             WHERE spec_class='blood' AND culture_positive AND org_name IS NOT NULL""").hadm_id)
sent=set(q("SELECT DISTINCT hadm_id FROM work.neo_cx WHERE spec_class='blood'").hadm_id)
rx=q("""SELECT hadm_id, starttime::timestamp s, stoptime::timestamp e, route
        FROM work.neo_rx WHERE drug_class='antimicrobial'""")
rx=rx[rx.route.isin(SYSTEMIC_ROUTES)].dropna(subset=["s","e"])
rx=rx[rx.e>rx.s]
abx={}
for h,g in rx.groupby("hadm_id"):
    iv=g[["s","e"]].sort_values("s").values
    merged,(cs,ce)=[],tuple(iv[0])
    for s,e in iv[1:]:
        if s<=ce: ce=max(ce,e)
        else: merged.append((cs,ce)); cs,ce=s,e
    merged.append((cs,ce))
    abx[h]=sum((e-s)/np.timedelta64(1,"h") for s,e in merged)/24.0

df=adm[adm.hadm_id.isin(set(bili.hadm_id))].copy()
df["bc_pos"]=df.hadm_id.isin(pos)
df["bc_sent"]=df.hadm_id.isin(sent)
df["abx_days"]=df.hadm_id.map(abx)
b=bili.merge(df[["hadm_id","subject_id","bc_pos","bc_sent","abx_days"]],on="hadm_id",how="inner")
b["group"]=np.where(b.bc_pos,"pos",
            np.where(~b.bc_sent & (b.abx_days.isna()|(b.abx_days==0)),"no_infection","other"))

bw=q("""SELECT hadm_id, MAX(drg_code::text) AS apr_bw FROM hosp.drgcodes
        WHERE drg_type='APR' AND drg_code::text IN (%s) GROUP BY 1"""
     % ",".join("'%s'"%c for c in APR_BW_CODES))
sev=q("""SELECT hadm_id, MAX(NULLIF(drg_severity,''))::int AS sev,
                MAX(NULLIF(drg_mortality,''))::int AS mort
         FROM hosp.drgcodes WHERE drg_type='APR' GROUP BY 1""")
# ICD-9 765.x = disorders relating to short gestation / low birthweight -> prematurity proxy
pre=q("""SELECT DISTINCT hadm_id FROM hosp.diagnoses_icd
         WHERE icd_code LIKE '765%'""")
pre["d_preterm"]=1

g=b[b.group.isin(["pos","no_infection"])].copy()
m=g[g.bili>0].merge(bw,on="hadm_id",how="left").merge(sev,on="hadm_id",how="left").merge(pre,on="hadm_id",how="left")
m["bw_rank"]=pd.to_numeric(m.apr_bw.map(BW_ORDER),errors="coerce")
m["logb"]=np.log(m.bili); m["age_d"]=m.age_hours/24.0
m["infect"]=(m.group=="pos").astype(int)
m["d_preterm"]=m.d_preterm.fillna(0).astype(int)
d=m.dropna(subset=["logb","age_d","bw_rank","sev"]).copy()
print("analysis sample: %d measurements / %d admissions / %d infants" %
      (len(d),d.hadm_id.nunique(),d.subject_id.nunique()))
print("preterm proxy prevalence: exposed %.1f%% vs unexposed %.1f%%" %
      (100*d[d.infect==1].d_preterm.mean(),100*d[d.infect==0].d_preterm.mean()))

BASE="logb ~ infect + age_d + bw_rank"
specs=[
 ("primary (age + birth-weight band)", BASE),
 ("+ severity", BASE+" + sev"),
 ("+ severity + mortality", BASE+" + sev + mort"),
 ("+ preterm ICD proxy", BASE+" + d_preterm"),
 ("FULLY ADJUSTED (age + BW band + severity + mortality + preterm)", BASE+" + sev + mort + d_preterm"),
]
rows=[]
for label,spec in specs:
    r=smf.ols(spec,data=d).fit(cov_type="cluster",cov_kwds={"groups":d.hadm_id})
    ci=r.conf_int().loc["infect"]
    row=dict(model=label,measurements=int(r.nobs),exposed_admissions=int(d[d.infect==1].hadm_id.nunique()),
             beta=round(float(r.params["infect"]),4),
             pct=round(100*(np.exp(r.params["infect"])-1),1),
             ci_low=round(float(ci[0]),4),ci_high=round(float(ci[1]),4),
             ci_low_pct=round(100*(np.exp(ci[0])-1),1),ci_high_pct=round(100*(np.exp(ci[1])-1),1),
             p=float(r.pvalues["infect"]))
    rows.append(row)
    print("%-62s beta=%+.4f (%+.1f%%) CI[%.3f,%.3f] p=%.3g" %
          (label,row["beta"],row["pct"],row["ci_low"],row["ci_high"],row["p"]))

pd.DataFrame(rows).to_csv(OUT,index=False,encoding="utf-8-sig")
print("\nwritten",OUT)
con.close()
