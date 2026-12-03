"""Minimal .xlsx reader using only the standard library.

Why: openpyxl is not in the pinned environment and adding a dependency changes the lock. This
reads the first worksheet of an .xlsx into a pandas DataFrame (first row = header). It handles
shared strings, inline strings and numeric cells, which is all the GDSC fitted-dose-response
tables use. It does not evaluate formulas, styles or dates.
"""
from __future__ import annotations

import re
import zipfile
from xml.etree import ElementTree as ET

import pandas as pd

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
_COL = re.compile(r"([A-Z]+)")


def _col_index(ref: str) -> int:
    letters = _COL.match(ref).group(1)
    n = 0
    for ch in letters:
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def read_xlsx(path, sheet_index: int = 1) -> pd.DataFrame:
    with zipfile.ZipFile(path) as z:
        shared: list[str] = []
        if "xl/sharedStrings.xml" in z.namelist():
            for _, el in ET.iterparse(z.open("xl/sharedStrings.xml")):
                if el.tag.endswith("}si"):
                    shared.append("".join(t.text or "" for t in el.iter() if t.tag.endswith("}t")))
                    el.clear()
        rows: list[list] = []
        with z.open(f"xl/worksheets/sheet{sheet_index}.xml") as f:
            for _, el in ET.iterparse(f):
                if not el.tag.endswith("}row"):
                    continue
                vals: dict[int, object] = {}
                for c in el:
                    ref = c.get("r")
                    t = c.get("t")
                    v = c.find("m:v", NS)
                    if t == "inlineStr":
                        txt = "".join(x.text or "" for x in c.iter() if x.tag.endswith("}t"))
                        vals[_col_index(ref)] = txt
                    elif v is None or v.text is None:
                        continue
                    elif t == "s":
                        vals[_col_index(ref)] = shared[int(v.text)]
                    elif t in ("str", "b", "e"):
                        vals[_col_index(ref)] = v.text
                    else:
                        vals[_col_index(ref)] = float(v.text)
                if vals:
                    width = max(vals) + 1
                    rows.append([vals.get(i) for i in range(width)])
                el.clear()
    header = rows[0]
    body = [r + [None] * (len(header) - len(r)) for r in rows[1:]]
    return pd.DataFrame(body, columns=header)
