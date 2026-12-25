"""Check every integer cap 1..300. The sign is not assumed monotone.

Independent cut boxes certify many positive signs. Explicit calendars
certify all negative signs. Only near the switch do we need the joint search.
"""
from bisect import bisect_left
from collections import Counter
from itertools import accumulate
from math import lcm,ceil
from calendar_bound import Calendar,cohort
from inputs import ROOT,TEST,SITES,F,load,write,data
from late_days import trio
from levels import LayerCell

N=300
WIDTHS=range(1,N+1)
def all_scores(cell,floor):
    # m omitted control rows. All enter with score 1 (tagged 0 in real
    # time) or at the current cap. For every prefix precompute the
    # missing-active breakpoints and integrated losses at each length.
    assert cell.h==N
    d=cell.d
    sy=cell.fixed_p+cell.m*cell.yunit
    best=[]
    for ell in range(cell.m+1):
        B=[b+(cell.m-ell*int(j>=floor))*cell.yunit for j,b in enumerate(cell.base)]
        by_arm=[]
        for A,p,_,m,w in cell.arms:
            neg=[-b-max(a-sy,p-d)for a,b in zip(A,B)]
            cum=[0]+list(accumulate(neg))
            both=[0]+list(accumulate(a+b for a,b in zip(A,B)))
            # Sum of 2 max(-B, max(A-sy,p-d)+kw) - (A+kw-B).
            def loss(h,k):
                j=min(h,bisect_left(neg,k*w))
                return -both[h]-2*cum[j]+(2*j-h)*k*w
            vals=[]
            for h in WIDTHS:
                a=neg[h//2]//w
                values=[loss(h,max(0,min(m,a)))]
                if 0<=a<m:values.append(loss(h,a+1))
                vals.append(min(values))
            by_arm.append(vals)
        best.append([sum(v)for v in zip(*by_arm)])
    def avg(v):return [F(min(z),d*len(cell.arms))for z in zip(*v)]
    Fmin=avg(best)
    # The active withdrawals can score zero, control withdrawals H.
    Dlow=list(accumulate(F(sum(a[j] for a,*_ in cell.arms),d*len(cell.arms))
                    -F(cell.base[j]+cell.yunit*cell.m,d)for j in range(N)))
    return Fmin,Dlow

def independent(rows,separate,real):
    totals={k:[F()]*N for k in ('free','ref','D','D13')}
    def add(k,items):
        totals[k]=[a+min(t)for a,t in zip(totals[k],zip(*items))]
    for s in SITES:
        xs,c=cohort(s,rows,separate)
        cache={}
        def get(y,q,tag):
            key=y,q,tag
            if key not in cache:
                d=len(xs[y])*lcm(len(c[y]),*map(len,xs[y]))
                obj=LayerCell(xs[y],c[y],q,d,h=N,left=tag)
                f,v=all_scores(obj,int(not real))
                assert f[149]==F(LayerCell(xs[y],c[y],q,d,h=150,left=tag).optimize(
                    0,(int(not real),)*obj.m,F(1,2))[0],d)
                cache[key]=(f,v)
            return cache[key]
        for y in TEST:
            lo,_,hi=trio(s,y)
            options=[get(y,q,left) for q in range(lo,hi+1)
                     for left in ((False,True)if real and q>lo and (q,1)in c[y]else(False,))]
            add('free',[a for a,v in options]); add('D',[v for a,v in options])
        cuts={trio(s,y,'ref13')for y in TEST}
        assert len(cuts)==1
        lo,_,hi=cuts.pop()
        options=[]
        for q in range(lo,hi+1):
            both=real and q>lo and any((q,1)in c[y]for y in TEST)
            for left in ((False,True)if both else (False,)):
                z=[get(y,q,left)for y in TEST]
                options.append([[sum(v)for v in zip(*t)]for t in zip(*z)])
        add('ref',[a for a,v in options]);add('D13',[v for a,v in options])
    return totals

def example(rows,st,real):
    # One fixed calendar per design. Once both scores are positive their
    # rank order is independent of the cap. Use the pairing at cap 300.
    if real:
        design='stratified' if st else 'pooled'
        p=[a for a in load(ROOT/'results/real_dates.csv')if
           a['template']=='limit'and a['design']==design]
    else:
        p=load(ROOT/'inputs'/('stratified.csv' if st else 'candidate.csv'))
    for a in p:
        if a['site']=='UT' and int(a['year'])==2005 and int(a['removed'])==5:
            a['imputed']=F(1094999,1000)if real else 1095
        if F(a['imputed'])>=1400:a['imputed']=2000
    table={}
    for s in SITES:
        xs,c=cohort(s,rows,st)
        completed={}
        for y,g in c.items():
            hidden=[a for a in p if s==a['site']and y==int(a['year'])]
            assert [int(a['last'])for a in hidden]==[t for t,e in g if not e]
            assert all(F(a['imputed'])>=int(a['last'])for a in hidden)
            completed[y]=[t for t,e in g if e]+[F(a['imputed'])for a in hidden]
        scores=[F()]*N
        for y,arms in xs.items():
            mass=Counter()
            for yr,z in completed.items():
                if yr!=y:
                    for t in z:mass[t]+=F(1,len(z))
            r=F(72,5)
            for q in sorted(mass):
                r-=mass[q]
                if r<=0:break
            for j,arm in enumerate(arms):
                d=lcm(len(arm),len(c[y]))
                k=(2-int(real))if st and (s,y,j)==('TJL',2009,0) else 0
                assert k<=sum(1-e for t,e in arm)and all(t<q for t,e in arm if not e)
                a=sorted(([v-q for v,e in arm if e and v>q]+[2000-q]*k)*(d//len(arm)),reverse=True)
                b=sorted([v-q for v in completed[y]if v>q]*(d//len(c[y])))
                ov=max(len(a)+len(b)-d,sum(u>v for u,v in zip(a,b)))
                terms=Counter(a[ov:]+b[:ov])
                terms.subtract(a[:ov]+b[ov:])
                for h in WIDTHS:
                    scores[h-1]+=F(sum(w*min(t,h)for t,w in terms.items()),d*len(arms))
        table[s]=scores
    return table

def joint_lower(rows,st,real,h,table):
    total=F()
    for site in SITES:
        a=Calendar(site,rows,st,F(1,2),(0,0),real,h)
        a.target=ceil(table[site][h-1]*a.d)
        a.verify(True)
        # A terminal relaxation below the proposed site target still
        # supplies a lower bound. Use the least, including all such leaves.
        slack=min([0]+[v[0]for v in a.bad])
        total+=F(a.target+slack,a.d)
    return total

def run():
    g=data();out=[]
    for real in (False,True):
        pooled={}
        for st in (False,True):
            v=independent(g,st,real)
            demo=example(g,st,real)
            positive=[];pos13=[];needed=[]
            for h in WIDTHS:
                i=h-1
                assert v['D'][i]>0 and v['D13'][i]>0
                lo=v['free'][i]
                hi=sum(demo[s][i]for s in SITES)
                scope='cell'
                if st and pooled[h]>lo:
                    lo=pooled[h];scope='pooled'
                if lo<=0<hi:
                    lo=max(lo,joint_lower(g,st,real,h,demo))
                    scope='joint'
                    needed.append(h)
                assert lo<=hi and (lo>0 or hi<0), (st,real,h,lo,hi)
                if not st:pooled[h]=lo
                if lo>0:positive.append(h)
                assert v['ref'][i]!=0
                if v['ref'][i]>0:pos13.append(h)
                out.append(dict(grid='real'if real else 'whole',design='stratified'if st else 'pooled',
                    cap=h,main_D_floor=v['D'][i]/12,reference_D_floor=v['D13'][i]/12,
                    unlinked_floor=v['free'][i]/12,lower=lo/12,example=hi/12,lower_method=scope,
                    reference_inf=v['ref'][i]/12,main_forced=lo>0,reference_forced=v['ref'][i]>0))
            assert positive==list(range(1,len(positive)+1)) and pos13==list(range(1,len(pos13)+1))
            print('Times',real,'separate',st,'first counterexamples',len(positive)+1,len(pos13)+1,
                  'linked runs',needed,flush=True)
    write(ROOT/'results'/'windows.csv',out)
if __name__=='__main__':run()
