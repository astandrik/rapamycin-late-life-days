"""Attempt to prune feasible tables. Tiny exhaustive calendars exercise both grids."""
from calendar_bound import Calendar,cohort
from inputs import TEST,YEARS,ARMS,H,F,W
from math import lcm
from itertools import product
from collections import Counter
from functools import lru_cache

def toy():
    # Macroscopically different control-year sizes, ties and missing times.
    # The 90th percentile moves within and between integer ticks.
    # Known events bracket it even when all five hidden dates change.
    g={}
    for j,yr in enumerate(YEARS):
        last=102 if j in (0,1,4,6,10) else 101 if j in (2,7,9) else 100
        row=[(70,1),(80,1),(95,1),(100,1),(last,1)]
        if yr in TEST or yr==2014:row[0]=(60,0)
        if yr in (2006,2015):row.append((97,1))
        g['S',yr,'Control']=row
        for k,arm in enumerate(ARMS.get(yr,())):
            g['S',yr,arm]=[(80,0),(90+k,1),(100+k,1),(121,1)]
    return g

def rankcost(x,y):
    # Evaluate tagged tails by sorting; -1 means non-entry.
    d=lcm(len(x),len(y))
    a=sorted([i for i in x if i>=0]*(d//len(x)),reverse=True)
    b=sorted([j for j in y if j>=0]*(d//len(y)))
    total=sum(a)-sum(b)
    return F(total-2*max(sum(a[:k])-sum(b[:k]) for k in
                    range(max(0,len(a)+len(b)-d),min(len(a),len(b))+1)),d)
def test(separate,real):
    g=toy()
    engine=Calendar('S',g,separate,F(1,2),(0,0),real)
    x,c=cohort('S',g,separate)
    events={j:[u for u,e in row if e]for j,row in c.items()}
    miss=[j for j in YEARS if len(c[j])!=len(events[j])]
    weights={j:engine.d//len(row)for j,row in c.items()}
    engine.target=engine.d*2000
    allowed={q for q,_ in engine.surviving(engine.lower)}
    @lru_cache(None)
    def cost(year,q,b,shift):
        def score(z):
            return -1 if z<=q else W((z+shift).__floor__(),(q+shift).__floor__())
        ys=[score(u)for u in events[year]+[b]]
        return sum(min(rankcost([score(v) if e else u for v,e in arm],ys)
                       for u in (-1,H)) for arm in x[year])/len(x[year])
    @lru_cache(None)
    def hist(year):
        return sum((Counter({t:days*weights[j] for t,days in Counter(events[j]).items()})
                    for j in YEARS if j!=year),Counter())
    @lru_cache(None)
    def cutoff(y,records):
        counts=hist(y).copy()
        for yr,u in zip(miss,records):
            if yr!=y:counts[u]+=weights[yr]
        acc=0
        for day in sorted(counts):
            acc+=counts[day]
            if acc*5>=72*engine.d:return day
        raise ArithmeticError('no crossing')
    ticks=(99,100,101,102,260)
    if real:ticks=(100,F(401,4),F(403,4),101,F(203,2),260)
    cases={}
    n=0
    for stamps in product(ticks,repeat=5):
        d=dict(zip(miss,stamps))
        q=tuple(cutoff(y,stamps) for y in TEST)
        z=tuple(int(d[y]<=t)for y,t in zip(TEST,q))
        for shift in ([0,F(1,4),F(1,2),F(3,4)] if real else [0]):
            code=[]
            val=0
            for i,(y,t) in enumerate(zip(TEST,q)):
                w=(t+shift).__floor__()
                tag=int(t<w and 2*w-1 in engine.cell[i])
                code.append(2*w-tag)
                val+=cost(y,t,d[y],shift)
            qt=tuple(code)
            scaled=val*engine.d
            assert scaled.denominator==1 and qt in allowed
            k=(qt,z)
            cases[k]=min(cases.get(k,int(scaled)),int(scaled))
            n+=1
    # For a target strictly worse than an achieved value, no pruning
    # certificate should be possible. Check every projected profile.
    for (q,z),v in cases.items():
        engine.target=v+1
        assert q in {i for i,s in engine.surviving(engine.lower)}
        data=engine.screens(q,z)
        assert data
        engine.bad=[]
        engine.refine(q,z,data)
        assert len(engine.bad)==1 and engine.bad[0][0]<0
    assert len(cases)>16 and any(len(set(q))>1 for q,z in cases)
    if real:assert any(any(i%2 for i in q)for q,z in cases)
    return n,len(cases)
if __name__=='__main__':
    for st,real in product((False,True),repeat=2):
        print('separate',st,'real',real,'projections / profiles',*test(st,real))
