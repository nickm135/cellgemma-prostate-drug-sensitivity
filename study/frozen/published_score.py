"""Apply the published Achilles viability weights to measured LINCS Level 5 signatures."""
from pathlib import Path
import argparse
import h5py
import numpy as np
import pandas as pd
from audit import download, gdsc_subset
from analysis import measured_viability, FWD
URL = "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/signatureSearchData/v0.1/lincs.h5"
WEIGHTS = "https://raw.githubusercontent.com/bence-szalai/Cell-death-signatures/master/models/achilles.csv"
SIG = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_sig_info.txt.gz"

def run(cache,out):
    s=pd.read_csv(download(SIG,cache/"sig1.gz"),sep="\t",low_memory=False)
    s=s[(s.pert_type=="trt_cp") & (s.pert_time==24) & (s.pert_idose=="10 µM") & s.cell_id.isin(["PC3","VCAP"])]
    ids=pd.read_csv(download(FWD+"Drugs_metadata.csv",cache/"fwd_drugs.csv"))[["pert_id","inchi_key"]].dropna()
    ids["inchi_key"]=ids.inchi_key.str.removeprefix("InChIKey=")
    key=s.merge(ids,on="pert_id")
    key=key.groupby(["pert_iname","cell_id"]).inchi_key.agg(lambda x: x.iloc[0] if x.nunique()==1 else None).dropna()
    p=pd.read_csv(out/"primary_panel.csv")
    weights=pd.read_csv(download(WEIGHTS,cache/"achilles.csv"),index_col=0)
    intercept=weights.loc["INTERCEPT","coefficient"]
    weights=weights.drop("INTERCEPT")
    records=[]
    with h5py.File(download(URL,cache/"measured.h5")) as h:
        ix=pd.Index(h["rownames"].asstr()[0]).get_indexer(weights.index)
        assert min(ix)>=0
        known=set(p.inchi_key)
        for n,label in enumerate(h["colnames"].asstr()[0]):
            name,cell,kind=label.rsplit("__",2)
            identity=key.get((name,cell))
            if kind=="trt_cp" and identity in known:
                score=intercept+np.dot(h["assay"][n,:][ix],weights.coefficient)
                records.append((identity,cell,score))
    d=pd.DataFrame(records,columns=["inchi_key","cell","score"]).pivot_table(index="inchi_key",columns="cell",values="score",aggfunc="median").dropna()
    d=p.merge(d,on="inchi_key")
    raw=measured_viability(gdsc_subset(cache,2,"raw"))
    v=raw[np.isclose(raw.CONC,10)].rename(columns={"PC-3":"observed_PC3_10uM","VCaP":"observed_VCaP_10uM"})
    d=d.merge(v[["DRUG_ID","observed_PC3_10uM","observed_VCaP_10uM"]],left_on="drug_id",right_on="DRUG_ID",how="left")
    diff=d.PC3-d.VCAP
    for name,delta in [("auc",d["auc_PC-3"]-d.auc_VCaP),("exact",d.observed_PC3_10uM-d.observed_VCaP_10uM)]:
        d[name+"_credit"]=(1+np.sign(diff)*np.sign(delta))/2
        print(name,d[name+"_credit"].count(),d[name+"_credit"].sum(),"always VCaP:",(delta>0).sum(),"always PC3:",(delta<0).sum())
    d.to_csv(out/"measured_published_score.csv",index=False)
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("cache",type=Path);parser.add_argument("output",type=Path)
    a=parser.parse_args();run(a.cache,a.output)
