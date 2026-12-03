"""Build the structure-matched primary panel and an exploratory measured-E2F check."""
from pathlib import Path
import argparse
import json
import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from audit import download, gdsc_subset

FWD="https://maayanlab.cloud/l1000fwd/download/"
E2F="https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=HALLMARK_E2F_TARGETS&fileType=grp"
A="PC-3"
B="VCaP"
C="LNCaP-Clone-FGC"

def panel(out,structures):
    d=pd.read_csv(out/"gdsc2_coverage.csv")
    d=d[d.same_library_grid & d.fit_bounds_match].merge(structures,on="drug_id",suffixes=("","_passport"))
    d=d[d.smiles.notna() & d.inchi_key.notna()].sort_values(["inchi_key","drug_id"])
    # Select the lowest eligible screening ID once per chemical, without using response.
    return d.drop_duplicates("inchi_key")

def measured_e2f(cache):
    f=download(FWD+"CD_signatures_LM_42809x978.gctx", cache/"cd.gctx")
    probe=pd.read_csv(download(FWD+"Probes_L1000_metadata.csv",cache/"probes.csv")).set_index("pr_id")
    drug=pd.read_csv(download(FWD+"Drugs_metadata.csv",cache/"fwd_drugs.csv"))
    drug["inchi_key"]=drug.inchi_key.str.removeprefix("InChIKey=")
    genes=set(download(E2F,cache/"e2f.grp").read_text().splitlines()[2:])
    with h5py.File(f) as h:
        meta=h["0/META/ROW"]
        df=pd.DataFrame({"sig":meta["id"].asstr()[:], "project":meta["batch"].asstr()[:],
                         "cell":meta["cell_id"].asstr()[:],"time":meta["pert_time"][:],
                         "pert_id":meta["pert_id"].asstr()[:],"dose":meta["pert_dose"][:]})
        symbols=probe.loc[h["0/META/COL/id"].asstr()[:],"pr_gene_symbol"]
        used=symbols.isin(genes).values
        df=df[df.cell.isin(["PC3","VCAP"]) & df.time.eq(24)].copy()
        # Ranks are within each profile. Lower E2F rank indicates stronger suppression.
        matrix=h["0/DATA/0/matrix"][:][:,df.index].T
        df["score"]=rankdata(matrix,axis=1)[:,used].mean(axis=1) / len(symbols)
    df["project"]=df.project.str.split("_").str[0]
    df=df.merge(drug[["pert_id","inchi_key"]].drop_duplicates(),on="pert_id").dropna(subset="inchi_key")
    pair=df.pivot_table(index=["inchi_key","project","dose"],columns="cell",values="score",aggfunc="median").dropna()
    return pair.groupby(["inchi_key","dose"]).median().reset_index(), int(used.sum())

def measured_viability(raw):
    controls=raw[raw.TAG.isin(["NC-1","B"])].pivot_table(index="SCAN_ID", columns="TAG",values="INTENSITY",aggfunc="median")
    x=raw[raw.TAG.str.match(r"^L\d+-D\d+-S$") & raw.CONC.gt(0) & np.isfinite(raw.INTENSITY)].join(controls,on="SCAN_ID")
    assert x["NC-1"].gt(x["B"]).all()
    x["viability"]=(x.INTENSITY-x.B)/(x["NC-1"]-x.B)
    scan=x.groupby(["DRUG_ID","CELL_LINE_NAME","CONC","SCAN_ID"],as_index=False).viability.median()
    return scan.pivot_table(index=["DRUG_ID","CONC"],columns="CELL_LINE_NAME",values="viability",aggfunc="median").dropna(subset=[A,B,C]).reset_index()

def shortcut(diff):
    sign=np.sign(diff)
    return float(np.mean((1+np.sign(sign.sum()-sign)*sign)/2))

def main(cache,out,structures):
    p=panel(out,structures)
    p.to_csv(out/"primary_panel.csv",index=False)
    scores,gene_count=measured_e2f(cache)
    raw=measured_viability(gdsc_subset(cache,2,"raw"))
    joined=p.merge(scores,on="inchi_key")
    observed=joined.merge(raw,left_on="drug_id",right_on="DRUG_ID")
    matches=observed[np.isclose(observed.dose,observed.CONC,rtol=1e-4,atol=1e-9)].sort_values("dose").drop_duplicates("inchi_key",keep="last").copy()
    matches["score_PC3_minus_VCaP"]=matches.PC3-matches.VCAP
    matches["viability_PC3_minus_VCaP"]=matches[A]-matches[B]
    matches["direction_credit"]=(1+np.sign(matches.score_PC3_minus_VCaP)*np.sign(matches.viability_PC3_minus_VCaP))/2
    matches.to_csv(out/"measured_e2f_exact_dose.csv",index=False)
    broad=joined.sort_values("dose").drop_duplicates("inchi_key",keep="last").copy()
    broad["auc_PC3_minus_VCaP"]=broad["auc_"+A]-broad["auc_"+B]
    broad["direction_credit"]=(1+np.sign(broad.PC3-broad.VCAP)*np.sign(broad.auc_PC3_minus_VCaP))/2
    broad.to_csv(out/"measured_e2f_auc_exploratory.csv",index=False)
    print("GDSC2 strict panel",len(p),"E2F landmark symbols",gene_count)
    for x,y in ((A,B),(A,C),(B,C)):
        d=p["auc_"+x]-p["auc_"+y]
        print(x,y,"leave-one-compound-out baseline:",shortcut(d), "first line more sensitive:",sum(d<0))
    for label,d,col in [("exact dose",matches,"viability_PC3_minus_VCaP"),("AUC across doses",broad,"auc_PC3_minus_VCaP")]:
        print(label,len(d),"direction credit",d.direction_credit.sum(),"baseline",shortcut(d[col]) if len(d) else None)

if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("cache",type=Path); args.add_argument("output",type=Path)
    a=args.parse_args()
    main(a.cache,a.output,pd.read_csv(a.cache/"structures.csv"))
