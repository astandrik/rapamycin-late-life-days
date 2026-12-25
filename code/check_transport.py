"""Optional independent witness check using SciPy/HiGHS, then exact LP duality.

No imports from the optimization code. Works on the supplied CSV tables.
It checks matching optima at specified completions, not calendar lower bounds.
"""
import csv,math
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
def scaled(x):
    u=1000*Q(x)
    assert u.denominator==1
    return int(u)

@lru_cache(None)
def lp(left,right):
    pool=math.lcm(len(left),len(right))
    x,y=Counter(left),Counter(right)
    n,m=len(x),len(y)
    supply=np.array([u*(pool//len(left))for u in x.values()])
    demand=np.array([v*(pool//len(right))for v in y.values()])
    c=np.array([[a*int(b==0)-b*int(a==0)for b in y] for a in x],dtype=np.int64)
    mat=np.vstack([np.repeat(np.eye(n),m,axis=1),np.tile(np.eye(m),n)])
    res=linprog(c.ravel(),A_eq=mat,b_eq=np.r_[supply,demand],bounds=(0,None),method='highs')
    assert res.success
    # Round the proposed certificates, then require exact integral identities.
    f=[[int(round(t))for t in row]for row in res.x.reshape(n,m)]
    prices=[int(round(t))for t in res.eqlin.marginals]
    assert min(min(row)for row in f)>=0
    assert list(map(sum,f))==supply.tolist() and list(map(sum,zip(*f)))==demand.tolist()
    assert all(prices[i]+prices[n+j]<=int(c[i,j])for i in range(n)for j in range(m))
    obj=sum(int(c[i,j])*f[i][j] for i in range(n)for j in range(m))
    assert obj==sum(int(mass)*k for mass,k in zip([*supply,*demand],prices,strict=True))
    return Q(obj,1000*pool)

def solve(dates,st,late,detail=None,records=None):
    active=defaultdict(list);control=defaultdict(list);removed=defaultdict(list)
    fills={(a['site'],int(a['year']),int(a['removed'])):
           (scaled(a['last']),scaled(a['imputed']))for a in dates}
    nb=Counter()
    assert len(fills)==len(dates)==151
    for row in (read('inputs/itp.csv')if records is None else records):
        s,y,g=row['site'],int(row['year']),row['arm']
        val=scaled(row['days'])
        if g=='Control':
            if not int(row['event']):
                nb[s,y]+=1
                before,u=fills.pop((s,y,nb[s,y]))
                assert before==val<=u
                removed[s,y].append(u)
                val=u
            control[s,y].append(val)
        else:
            if (s,y,g)==('TJL',2009,'Rapa_lo') and not int(row['event'])and late:
                val=1_600_000
                late-=1
            active[s,y,g if st else 'all'].append(val)
    assert not late and not fills
    D=U=Q()
    count=ch=cases=0;qs=[]
    for s in ('TJL','UM','UT'):
        for y in (2005,2006,2009,2015):
            others=[times for (a,j),times in control.items()if a==s and j!=y]
            assert len(others)==16
            unit=math.lcm(10,*map(len,others))
            rem=144*unit//10
            for t,k in sorted((t,unit//len(seq))for seq in others for t in seq):
                rem-=k
                if rem<=0:break
            qs.append(Q(t,1000))
            def w(seq):return tuple(sorted(max(0,min(150000,u-t))for u in seq))
            b=w(control[s,y])
            m=sum(v>t for v in removed[s,y])
            count+=m
            if s=='TJL' and y in (2006,2009):ch+=m
            gs=[g for a,j,g in active if (s,y)==(a,j)]
            for g in gs:
                a=w(active[s,y,g])
                cases+=1
                u=lp(a,b)
                v=(Q(sum(a),len(a))-Q(sum(b),len(b)))/1000
                if detail is not None:
                    dr,=[r for r in detail if r['site']==s and int(r['year'])==y and
                        (r['arm']==g or r['arm']=='combined')]
                    assert Q(dr['q'])==qs[-1] and Q(dr['U'])==u and Q(dr['D'])==v
                D+=v/(12*len(gs));U+=u/(12*len(gs))
    return D,U,count,ch,qs,cases

def run():
    checks=0
    for design in ('pooled','stratified'):
        st=design=='stratified'
        v=read('results/'+design+'_proof.csv')[0]
        detail=read('results/'+design+'_witness.csv')
        plan=read('inputs/'+('stratified.csv'if st else 'candidate.csv'))
        d,u,n,j,q,k=solve(plan,st,3*st,detail)
        assert (d,u,u/d)==tuple(Q(v[t])for t in ('D','U','ratio'))
        checks+=k
    for table in ['count_examples','real_examples']:
        for a in read('results/'+table+'.csv'):
            st=a['design']=='stratified'
            if table=='count_examples':
                plan=read('inputs/'+a['file'])
                late=int(a['active_at_cap'])
            else:
                plan=[r for r in read('results/real_dates.csv')if
                      (a['design'],a['template'])==(r['design'],r['template'])]
                late=3*st
            d,u,n,j,q,k=solve(plan,st,late)
            assert (d,u,u/d)==tuple(Q(a[t])for t in ('D','U','ratio'))
            assert (n,j)==(int(a['late_of_86']),int(a['late_of_64']))
            if table=='real_examples':assert q==list(map(Q,a['thresholds'].split()))
            checks+=k
    # Independently rebuild the 79-entrant calendar from the published
    # count example without calling the calendar search.
    plan=read('inputs/global_break.csv')
    for r in plan:
        if r['site']!='TJL':continue
        n=int(r['removed'])
        if r['year']=='2006':
            r['imputed']=str(1142 if n<=3 else 1143 if n==4 else 1154 if n<=18 else 1400)
        if r['year']=='2009':
            r['imputed']=str(1135 if n==1 else 1142 if n<=9 else 1400)
    for row in read('results/one_day.csv'):
        raw=read('inputs/itp.csv')
        for r in raw:
            if (r['site'],r['year'],r['arm'],r['days'],r['event'])==(
                'UT',row['UT_reference_change'],'Control','1094','1'):
                r['days']='1095'
        d,u,n,j,q,k=solve(plan,False,0,records=raw)
        assert n==79 and u/d==Q(row['ratio']) and d==Q(row['D']) and u==Q(row['U'])
        assert q[8]==Q(row['UT_2005_q'])
        checks+=k
    print('Exact primal and dual feasible with equal cost',checks,'comparisons,',lp.cache_info().misses,'distinct LPs')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertion checks required')
    run()
