"""Independent survival reconstruction and all-threshold sensitivity checks."""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from inputs import data,mean,W,H,SITES,TEST,YEARS,ARMS,ROOT,write
groups=data()
def by_cell(s,y):
    x=[groups[s,y,a] for a in ARMS[y]]
    return x,groups[s,y,'Control']
@lru_cache(None)
def km(s,y,a):
    g=groups[s,y,a]
    counts=Counter(g)
    days=[0]
    values=[F(1)]
    n=len(g)
    for t in sorted(set(t for t,e in g)):
        deaths=counts[t,1]
        if deaths:
            days.append(t)
            values.append(values[-1]*F(n-deaths,n))
        n-=deaths+counts[t,0]
    assert n==0
    return days,values
def S(s,y,a,t):
    u,v=km(s,y,a)
    return v[bisect_right(u,t)-1]
@lru_cache(None)
def fixed(s,y,policy):
    return sorted(t for t,e in groups[s,y,'Control'] if e or policy=='early')
@lru_cache(None)
def age(s,refs,policy,prob=90):
    assert len(set(refs))==len(refs)>0
    def attained(t):
        if policy=='KM':
            return sum(S(s,v,'Control',t) for v in refs)<=F((100-prob)*len(refs),100)
        val=sum(F(bisect_right(fixed(s,v,policy),t),len(groups[s,v,'Control'])) for v in refs)
        return val>=F(prob*len(refs),100)
    lo,hi=0,max(max(u for u,e in groups[s,y,'Control']) for y in refs)
    if not attained(hi):return None
    while hi-lo>1:
        m=(hi+lo)//2
        if attained(m):hi=m
        else:lo=m
    assert attained(hi) and not attained(hi-1)
    return hi
def trio(s,y,mode='main',omitted=0,prob=90):
    refs=tuple(v for v in YEARS if v!=y and v!=omitted and (mode=='main' or v not in TEST))
    return tuple(age(s,refs,policy,prob) for policy in ('early','KM','late'))
def tail(s,y,arms,q,h):
    p=mean(S(s,y,a,q) for a in arms)
    days=mean(sum(S(s,y,a,t) for t in range(q,q+h))for a in arms)
    return p,days
def band(x,y,q,h):
    def score(g,up):
        return F(sum((h if up and not e else W(t,q,h)) for t,e in g),len(g))
    lo=score(x,False)-score(y,True)
    hi=score(x,True)-score(y,False)
    return lo,hi
@lru_cache(None)
def cell(s,y,lo,q,hi,h):
    assert lo<=q<=hi
    x,c=by_cell(s,y)
    x=sum(x,[])
    opts=[band(x,c,t,h) for t in range(lo,hi+1)]
    low=min(a for a,b in opts)
    high=max(b for a,b in opts)
    p,dx=tail(s,y,ARMS[y],q,h)
    r,dy=tail(s,y,['Control'],q,h)
    return dict(site=s,year=y,nX=len(x),nY=len(c),removedX=sum(1-e for t,e in x),
                removedY=sum(1-e for t,e in c),qlo=lo,q=q,qhi=hi,ages=hi-lo+1,
                active=dx,control=dy,p=p,s=r,KM=dx-dy,low=low,high=high,
                at_late=opts[-1][0],at_early=opts[0][1],
                reach_low=min(band(x,c,t,1)[0] for t in range(lo,hi+1)),
                km_fixed_low=opts[q-lo][0],km_fixed_high=opts[q-lo][1])
def cells(mode='main',drop=0,p=90,h=150):
    out=[]
    for s in SITES:
        for y in TEST:
            if y==drop:continue
            dates=trio(s,y,mode,drop,p)
            if None in dates:return []
            out.append(cell(s,y,*dates,h))
    return out
def pretty(vals):
    return {k:('%.10f'%v if isinstance(v,F) else v) for k,v in vals.items()}
def summarize(name,items):
    if not items:return dict(spec=name,bounded=False)
    z={key:mean(r[key] for r in items) for key in ['active','control','p','s','KM','low','high','at_late',
                                                     'at_early','reach_low','km_fixed_low','km_fixed_high']}
    return dict(spec=name,bounded=True,**pretty(z),tight_low=(z['low']==z['at_late']),
                tight_high=(z['high']==z['at_early']),exact_low=z['low'],exact_high=z['high'],
                positive=sum(r['low']>0 for r in items),n=len(items))
def extra_tail():
    # Complete all control removals late and all other removals immediately.
    values=[]
    for s in SITES:
        c={y:sorted(t if e else 1462 for t,e in groups[s,y,'Control']) for y in YEARS}
        for y in TEST:
            def reaches(day):
                return sum(F(bisect_right(l,day),len(l)) for j,l in c.items() if y!=j)>=F(76,5)
            lo,hi=0,1462
            while hi>lo+1:
                t=(lo+hi)//2
                if reaches(t):hi=t
                else:lo=t
            assert reaches(hi) and not reaches(lo)
            x,b=by_cell(s,y)
            values.append(mean(W(t,hi)for t,e in sum(x,[]))-mean(W(t,hi)for t in c[y]))
    return mean(values)
def run():
    main=cells()
    a=summarize('all',main)
    assert a['tight_low'] and a['tight_high']
    assert sum(r['ages'] for r in main)==394
    write(ROOT/'results'/'cells.csv',[dict(**pretty(r),exact_lo=r['low'],exact_hi=r['high'])for r in main])
    b=[a]
    for k in (*SITES,*TEST):
        key='site' if k in SITES else 'year'
        b.append(summarize('only_'+str(k),[v for v in main if v[key]==k]))
        b.append(summarize('exclude_'+str(k),[v for v in main if v[key]!=k]))
    b.append(summarize('remove_TJL_2009',[r for r in main if (r['site'],r['year'])!=('TJL',2009)]))
    b.append(summarize('remove_TJL_2006_2009',[r for r in main if r['site']!='TJL' or r['year'] not in (2006,2009)]))
    b.extend(summarize('omit_reference_and_test_'+str(y),cells(drop=y)) for y in YEARS)
    b.append(summarize('reference13',cells(mode='ref13')))
    b.extend(summarize('H'+str(h),cells(h=h)) for h in (30,60,90,120,150,180,200,300))
    b.extend(summarize('pct'+str(p),cells(p=p)) for p in (80,85,90,95))
    for row in b:
        row['adverse_example']=''
        if row['spec']=='pct95' and not row['bounded']:
            # This endpoint is separately constructed in check_report.py.
            row['adverse_example']=str(extra_tail())
    write(ROOT/'results'/'sensitivity.csv',b)
    print('ITP',a['exact_low'],a['exact_high'],a['KM'],a['positive'],'of',len(main))
    print('Drop a year, lowest',min(float(j['low']) for j in b if j['spec'].startswith('omit')))
if __name__=='__main__':run()
