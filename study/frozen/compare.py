"""Match study arms on five scaffold-grouped folds. Pass decoded predictions to test CellGemma."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge

def normalize(train,test):
    center=train.mean(axis=0)
    scale=np.sqrt(np.square(train-center).sum(axis=1).mean())
    return (train-center)/max(scale,1e-12),(test-center)/max(scale,1e-12)

def fold_features(panel):
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    fps=[];groups=[]
    for row in panel.itertuples():
        mol=Chem.MolFromSmiles(row.smiles)
        if mol is None:
            raise ValueError(f"Invalid chemical input: {row.inchi_key}")
        groups.append(MurckoScaffoldSmiles(mol=mol) or "acyclic")
        fps.append(gen.GetFingerprintAsNumPy(mol))
    return np.asarray(fps,dtype=float),np.asarray(groups)

def read_features(path,panel):
    # Input is line-resolved LFC from the frozen decoder, already aggregated over control plates.
    x=pd.read_csv(path)
    genes=[c for c in x.columns if c not in ["inchi_key","cell_line","dose_uM"]]
    if not genes or x.duplicated(["inchi_key","cell_line","dose_uM"]).any():
        raise ValueError("Expected one vector per compound, line and concentration.")
    blocks=[]
    for row in panel.itertuples():
        profiles=x[x.inchi_key==row.inchi_key]
        doses=np.array([float(v) for v in row.common_library_uM.split("|")])
        scaled=[]
        for cell in ["PC-3","VCaP"]:
            arr=profiles[profiles.cell_line==cell].set_index("dose_uM").sort_index()
            if len(arr)!=len(doses) or not np.allclose(arr.index, doses, rtol=1e-9, atol=1e-14):
                raise ValueError(f"Incomplete dose grid for {row.inchi_key} {cell}.")
            scaled.append(arr[genes].to_numpy(dtype=float))
        z=np.log(doses)
        blocks.append(np.trapezoid(scaled[0]-scaled[1],x=z,axis=0)/(z[-1]-z[0]))
    result=np.asarray(blocks)
    if not np.isfinite(result).all():
        raise ValueError("Non-finite expression feature.")
    return result

def compare(panel,features=None):
    x,g=fold_features(panel)
    y=(panel['auc_PC-3']-panel.auc_VCaP).to_numpy()
    pred=pd.DataFrame({"inchi_key":panel.inchi_key,"drug_name":panel.drug_name,"scaffold":g,"auc_difference":y})
    for k,(train,test) in enumerate(GroupKFold(n_splits=5).split(x,y,g),1):
        pred.loc[test,"fold"]=k
        pred.loc[test,"line_prior"]=np.sign(np.sign(y[train]).sum())
        ct,cv=normalize(x[train],x[test])
        arms={"chemistry":(ct,cv)}
        if features is not None:
            et,ev=normalize(features[train],features[test])
            arms["chemistry_plus_expression"]=(np.column_stack([ct,et]), np.column_stack([cv,ev]))
        for name,(a,b) in arms.items():
            pred.loc[test,name]=Ridge(alpha=1,solver="lsqr",tol=1e-8).fit(a,y[train]).predict(b)
    for name in arms.keys() | {"line_prior"}:
        pred[name+"_credit"]=(1+np.sign(y)*np.sign(pred[name]))/2
    return pred

if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("panel",type=Path);a.add_argument("output",type=Path);a.add_argument("--expression",type=Path)
    opt=a.parse_args();p=pd.read_csv(opt.panel)
    data=read_features(opt.expression,p) if opt.expression else None
    r=compare(p,data);r.to_csv(opt.output,index=False)
    print(r.filter(like="_credit").sum(),"/",len(p))
