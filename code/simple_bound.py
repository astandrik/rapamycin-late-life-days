"""Direct lower bound from fixed record scores. Independent of the calendar optimizer.

All calculations use only inputs/itp.csv. Column order 2005, 2006, 2009, 2015.
The numbers in COEFFICIENTS are multiples of one quarter, not fitted outcomes.
"""
from collections import Counter,defaultdict
import csv
from fractions import Fraction as F
from pathlib import Path
from math import lcm

ROOT=Path(__file__).resolve().parents[1]
TARGET=(2005,2006,2009,2015)
COEFFICIENTS={'TJL':(4,2,2,4),'UM':(4,4,4,4),'UT':(2,3,4,3)}
def records():
    a=defaultdict(list)
    with (ROOT/'inputs/itp.csv').open() as stream:
        for row in csv.DictReader(stream):
            a[row['site'],int(row['year']),row['arm']=='Control'].append(
                (int(row['days']),int(row['event'])))
    assert sum(map(len,a.values()))==5665
    return a

def domain(g,site,omit):
    groups=[v for (s,y,c),v in g.items() if s==site and c and y not in omit]
    assert len(groups)==17-len(omit)
    scale=lcm(10,*map(len,groups))
    level=9*len(groups)*scale//10
    def quantile(early):
        w=Counter()
        for rows in groups:
            for t,e in rows:
                if e or early:w[t]+=scale//len(rows)
        mass=0
        for t,v in sorted(w.items()):
            mass+=v
            if mass>=level:return t
        raise AssertionError('Unbounded cut')
    return quantile(True),quantile(False)

def price_path(g,s,y,coef,cut,allow_tied,limit):
    x=g[s,y,False]
    z=g[s,y,True]
    # Four times the score of one animal. Unknown active contributes >=0.
    # Missing control tags and exact known ties at an interior cut may
    # cost 2*price even at duration zero.
    xa=Counter(t-cut for t,e in x if e and t>cut)
    ya=Counter(t-cut for t,e in z if e and (t>cut or (t==cut and allow_tied)))
    loss=sum(1-e for _,e in z)
    res=[]
    for h in range(1,limit+1):
        c=coef*h
        left=sum(n*(2*min(4*min(h,t),c)-4*min(h,t)) for t,n in xa.items())
        right=sum(n*(4*min(h,t)-2*max(4*min(h,t),c)) for t,n in ya.items())-2*c*loss
        res.append(F(left,4*len(x))+F(right,4*len(z)))
    return res

def bound(g,shared):
    limit=150 if shared else 120
    sums=[F()]*limit
    for s,coef in COEFFICIENTS.items():
        parts=[]
        for j,y in enumerate(TARGET):
            lo,hi=domain(g,s,TARGET if shared else (y,))
            parts.append({q:price_path(g,s,y,coef[j],q,q>lo,limit) for q in range(lo,hi+1)})
        if shared:
            assert all(p.keys()==parts[0].keys() for p in parts)
            vals=[min(sum(p[q][i] for p in parts)for q in parts[0])for i in range(limit)]
        else:
            vals=[sum(min(row[i]for row in p.values())for p in parts)for i in range(limit)]
        sums=[a+b for a,b in zip(sums,vals)]
    return [v/12 for v in sums]

def run():
    g=records()
    table=[]
    for shared in (False,True):
        a=bound(g,shared)
        h=len(a)
        worst=min((v/i,i)for i,v in enumerate(a,1))
        assert worst[0]>0
        print('Reference years',13 if shared else 16,'up to',h,'min per day',
              str(worst[0]),float(worst[0]),'at',worst[1],'endpoint',str(a[-1]),float(a[-1]))
        table.extend(dict(reference_years=13 if shared else 16,cap=j,lower=v,
                          per_day=v/j)for j,v in enumerate(a,1))
    with (ROOT/'results/simple_bound.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
        w.writeheader();w.writerows(table)
if __name__=='__main__':run()
