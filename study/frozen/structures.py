"""Resolve public Sanger chemical identities to independently keyed SMILES."""
import io
import json
import subprocess
from pathlib import Path
from urllib.parse import urlencode
import pandas as pd

def get(url):
    return subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-time", "70", url])

def resolve(cache):
    entries = []
    for page in (1, 2):
        url = "https://api.cellmodelpassports.sanger.ac.uk/drugs?" + urlencode({
            "fields[drug]": "drug_name,pubchem,chembl,inchi_key,synonyms",
            "page[size]": 1000, "page[number]": page})
        path = cache / f"passport{page}.json"
        if not path.exists():
            path.write_bytes(get(url))
        entries.extend(json.loads(path.read_bytes())["data"])
    drugs = pd.DataFrame([{"drug_id": int(d["id"]), **d["attributes"]} for d in entries])
    keys = drugs.inchi_key.dropna().drop_duplicates().sort_values()
    structure = {}
    for offset in range(0, len(keys), 50):
        subset = ",".join(keys.iloc[offset:offset+50])
        path = cache / f"chembl_{offset}.json"
        if not path.exists():
            query = urlencode({"molecule_structures__standard_inchi_key__in": subset,
                               "limit":100, "only":"molecule_chembl_id,molecule_structures"})
            path.write_bytes(get("https://www.ebi.ac.uk/chembl/api/data/molecule.json?" + query))
        for item in json.loads(path.read_bytes())["molecules"]:
            m = item["molecule_structures"]
            if m and m["canonical_smiles"]:
                structure[m["standard_inchi_key"]] = m["canonical_smiles"], "ChEMBL"
    unresolved = drugs[~drugs.inchi_key.isin(structure) & drugs.inchi_key.notna()]
    cids = sorted({s for s in unresolved.pubchem.dropna().astype(str) if s.isdigit()})
    for offset in range(0, len(cids), 40):
        path = cache / f"pubchem_{offset}.csv"
        if not path.exists():
            batch = ",".join(cids[offset:offset+40])
            path.write_bytes(get(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{batch}/property/InChIKey,SMILES/CSV"))
        for row in pd.read_csv(path).itertuples():
            if pd.notna(row.SMILES):
                structure.setdefault(row.InChIKey, (row.SMILES, "PubChem"))
    drugs["smiles"] = drugs.inchi_key.map({k:v[0] for k,v in structure.items()})
    drugs["structure_source"] = drugs.inchi_key.map({k:v[1] for k,v in structure.items()})
    return drugs

if __name__ == "__main__":
    import sys
    cache = Path(sys.argv[1])
    cache.mkdir(exist_ok=True, parents=True)
    resolve(cache).to_csv(sys.argv[2], index=False)
