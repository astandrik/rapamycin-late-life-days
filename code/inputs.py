"""Numerical input conventions. Raw study labels are preserved in the extracts."""
from pathlib import Path
from fractions import Fraction as F
import csv
from collections import defaultdict
ROOT=Path(__file__).resolve().parents[1]
YEARS=tuple(y for y in range(2004,2022) if y!=2008)
TEST=(2005,2006,2009,2015)
SITES=('TJL','UM','UT')
ARMS={2005:('Rapa',),2006:('Rapa',),2009:('Rapa_lo','Rapa_mid','Rapa_hi'),
      2015:('rapa_hi_continuous',)}
H=150
def load(file):
    with Path(file).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))
def write(file,rows):
    with Path(file).open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)
def data():
    g=defaultdict(list)
    for r in load(ROOT/'inputs/itp.csv'):
        y,s,k=int(r['year']),r['site'],r['arm']
        assert s in SITES and y in YEARS and (k=='Control' or k in ARMS.get(y,()))
        t,e=int(r['days']),int(r['event'])
        assert t>0 and e in [0,1]
        g[s,y,k].append((t,e))
    assert len(g)==69 and sum(map(len,g.values()))==5665
    assert all(len(set(len(g[s,y,k]) for k in ARMS[y]))==1 for y in TEST for s in SITES)
    return g
def mean(seq):
    vals=list(seq)
    return sum(vals,F())/len(vals)
def W(t,q,h=H):
    return min(h,max(t-q,0))

