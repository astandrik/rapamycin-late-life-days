"""Verify the two transport matrices without the search code.

Each triple is a mass carrying the same control record and one of two
active partners. Positions are one-based within input order.
"""
import csv
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as F
from math import lcm
ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
def run():
    groups=defaultdict(list)
    for v in read('inputs/itp.csv'):
        groups[v['site'],int(v['year']),v['arm']].append((int(v['days']),int(v['event'])))
    plans=defaultdict(list)
    for v in read('results/fixed_pairs.csv'):
        plans[v['site'],int(v['year']),v['arm']].append(
            tuple(int(v[t])-1 for t in ['control_index','active_first','active_second'])+(int(v['units']),))
    assert set(plans)=={k for k in groups if k[2]!='Control'} and len(plans)==18
    table={(a['site'],int(a['year']),a['arm']):a for a in read('results/fixed_plans.csv')}
    results=[]
    variable=Counter()
    for (s,y,arm),p in sorted(plans.items()):
        v=table[s,y,arm]
        x=groups[s,y,arm];b=groups[s,y,'Control']
        n=int(v['N'])
        assert n==lcm(len(x),len(b))
        ref=[a for (ss,j,k),a in groups.items()if ss==s and j!=y and k=='Control']
        assert len(ref)==16
        def cutoff(early):
            vals=sorted((day,F(1,len(a)))for a in ref for day,e in a if early or e)
            need=F(72,5)
            for day,w in vals:
                need-=w
                if need<=0:return day
            raise AssertionError('unbounded')
        lo,hi=cutoff(True),cutoff(False)
        for t,m in enumerate([len(b),len(x),len(x)]):
            block=Counter()
            for rec in p:
                assert rec[3]>0
                block[rec[t]]+=rec[3]
            assert block==Counter({i:n//m for i in range(m)})
        def certain(row):return row[1]==1 and row[0]>hi
        def out(row):return row[1]==1 and row[0]<=lo
        terms=[]
        for ctr,i,j,w in p:
            if i!=j:assert certain(x[i])and certain(x[j])
            if out(b[ctr])or (out(x[i])and out(x[j])):continue
            assert certain(x[i])and certain(x[j])
            assert certain(b[ctr])or b[ctr][1]==0
            if not certain(b[ctr]):
                assert s=='TJL' and y==2009 and b[ctr][0]<lo
                variable[ctr]+=F(w,36*n)
            terms.append((x[i][0],x[j][0],b[ctr][0] if certain(b[ctr])else None,w))
        # Every break of these continuous envelopes is at an integer.
        def estimate(q):
            def score(t):return min(150,t-q)
            e1=e2=0
            for left,right,c,t in terms:
                e1+=t*(score(left)-(score(c) if c is not None else 0))
                e2+=t*(score(right)-(score(c) if c is not None else 150))
            return F(e1,n),F(e2,n)
        bounds=[estimate(q)for q in range(lo,hi+1)]
        entry=[F(sum(w for i,j,c,w in terms if c is not None),n),
               F(sum(w for i,j,c,w in terms),n)]
        assert entry[0]>0
        local=entry+[max(a for a,b in bounds),min(b for a,b in bounds)]
        assert local==[F(v[t])for t in ('minimum_mass','maximum_mass','upper_K_first','lower_K_second')]
        results.append([z/(36 if y==2009 else 12)for z in local])
    l,u,k,j=map(sum,zip(*results))
    assert (l,u,k,j)==(F(35,572),F(3923,61776),F(-50803,24288),F(13395025,3788928))
    assert sorted(3456*w for w in variable.values())==[1,1,3,3]
    attained={l}
    for w in variable.values():attained|={r+w for r in attained}
    assert attained=={l+F(j,3456)for j in range(9)} and max(attained)==u
    assert k/u<-F(329,10) and j/u>F(556,10)
    d=F(115599365,2841696)
    assert 1-k/d>F(1051,1000) and 1-j/d<F(914,1000)
    print('PASS two fixed plans',len(plans),'strata and',sum(map(len,plans.values())),'weighted triples')
if __name__=='__main__':run()
