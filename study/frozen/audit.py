"""Audit GDSC fitted curves and single-drug well concentrations, and LINCS controls."""
import argparse
import csv
import gzip
import io
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

LINES = ["PC-3", "VCaP", "LNCaP-Clone-FGC"]
GDSC = "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/"
NCBI = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
INST = [NCBI+"GSE92nnn/GSE92742/suppl/GSE92742_Broad_LINCS_inst_info.txt.gz",
        NCBI+"GSE70nnn/GSE70138/suppl/GSE70138_Broad_LINCS_inst_info_2017-03-06.txt.gz"]

def download(url, path):
    if not path.exists():
        tmp = path.with_suffix(path.suffix+".part")
        subprocess.run(["curl","-fsSL","--retry","2","--max-time","600",url,"-o",str(tmp)],check=True)
        tmp.replace(path)
    return path

def gdsc_subset(cache, version, kind):
    out = cache / f"gdsc{version}_{kind}.csv"
    if out.exists():
        return pd.read_csv(out)
    name = f"GDSC{version}_" + ("public_raw_data_27Oct23.csv.zip" if kind=="raw" else "fitted_dose_response_27Oct23.csv")
    source = download(GDSC+name, cache/name)
    with source.open("rb") as fin:
        if kind=="raw":
            archive=zipfile.ZipFile(fin)
            stream=archive.open(archive.namelist()[0])
        else:
            stream=fin
        result=[]
        for chunk in pd.read_csv(stream, chunksize=150000,low_memory=False):
            result.append(chunk[chunk.CELL_LINE_NAME.isin(LINES)])
    frame=pd.concat(result,ignore_index=True)
    frame.to_csv(out,index=False)
    return frame

def audit_curves(fits, raw):
    fits=fits[fits.WEBRELEASE.eq("Y") & np.isfinite(fits.AUC) & fits.CELL_LINE_NAME.isin(LINES)].copy()
    assert not fits.duplicated(["DRUG_ID","CELL_LINE_NAME"]).any()
    wide=fits.pivot(index="DRUG_ID",columns="CELL_LINE_NAME",values="AUC")[LINES].dropna()
    eligible=raw[raw.CONC.gt(0) & np.isfinite(raw.INTENSITY) & raw.CELL_LINE_NAME.isin(LINES)]
    def grids(rows):
        by_line=rows.groupby(["DRUG_ID","CELL_LINE_NAME"]).CONC.agg(set).unstack().reindex(columns=LINES).dropna()
        return {int(idx):list(row) for idx,row in by_line.iterrows()}
    titrated=grids(eligible[eligible.TAG.str.match(r"^(L|R|PC)\d+-D\d+-S$")])
    library=grids(eligible[eligible.TAG.str.match(r"^L\d+-D\d+-S$")])
    meta=fits.drop_duplicates("DRUG_ID").set_index("DRUG_ID")
    rows=[]
    for idx, auc in wide.iterrows():
        observed=titrated.get(idx,[set()])
        ordinary=library.get(idx,[set()])
        shared=sorted(set.intersection(*observed))
        common=sorted(set.intersection(*ordinary))
        fit=fits[fits.DRUG_ID.eq(idx)]
        equal_bounds=fit.MIN_CONC.nunique()==1 and fit.MAX_CONC.nunique()==1
        bounds_match=bool(common and np.isclose(common[0],fit.MIN_CONC.iloc[0],rtol=.005,atol=5.1e-7)
                          and np.isclose(common[-1],fit.MAX_CONC.iloc[0],rtol=.005,atol=5.1e-7))
        rows.append({"drug_id":idx, "drug_name":meta.loc[idx,"DRUG_NAME"], "pathway":meta.loc[idx,"PATHWAY_NAME"],
                     "n_shared_tested":len(shared),"n_shared_library":len(common),
                     "same_library_grid":bool(common and all(s==ordinary[0] for s in ordinary)),
                     "fit_bounds_match":equal_bounds and bounds_match,
                     "common_uM":"|".join(map(str,shared)), "common_library_uM":"|".join(map(str,common)),
                     **{"auc_"+line:auc[line] for line in LINES}})
    return pd.DataFrame(rows)

def audit_controls(cache):
    records=[]
    for n,url in enumerate(INST,1):
        path=download(url,cache/f"inst{n}.gz")
        cols=["inst_id","cell_id","pert_iname","pert_type","pert_time","pert_time_unit"]
        df=pd.read_csv(path,compression="gzip",sep="\t",usecols=cols,low_memory=False)
        keep=(df.pert_iname.eq("DMSO") & df.pert_type.eq("ctl_vehicle") &
              df.pert_time.eq(24) & df.pert_time_unit.eq("h") & df.cell_id.isin(["PC3","VCAP","LNCAP"]))
        selected=df[keep].copy()
        selected["project"]=selected.inst_id.str.split("_").str[0]
        selected["phase"]=n
        records.append(selected.groupby(["phase","project","cell_id"],as_index=False).size())
    return pd.concat(records,ignore_index=True)

def main(cache,out):
    cache.mkdir(exist_ok=True,parents=True)
    out.mkdir(exist_ok=True,parents=True)
    for v in (1,2):
        curves=audit_curves(gdsc_subset(cache,v,"fits"), gdsc_subset(cache,v,"raw"))
        curves.to_csv(out/f"gdsc{v}_coverage.csv",index=False)
    audit_controls(cache).to_csv(out/"lincs_controls.csv",index=False)

if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("cache",type=Path); args.add_argument("output",type=Path)
    a=args.parse_args();main(a.cache,a.output)
