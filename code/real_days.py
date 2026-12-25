"""Sensitivity to arbitrary real completions. Recorded events remain fixed.
Templates are proposed witnesses, never used to remove calendar branches.
"""
from collections import Counter
from math import lcm
from calendar_bound import Calendar,cohort
from inputs import F,YEARS,SITES,TEST,H,W,ROOT,write,data
from counts import prove_site,CONT,SLOPE

def exception_times(separate,kind,e):
    # All exceptional dates are an integer plus c*e, -2 <= c <= 1.
    # Within a site-year use the listed dates in order on removed rows.
    a=1 if separate else 3
    b=11 if separate else 9
    n=0
    if kind=='focus':
        n=6 if separate else 7
    if kind=='global':n=3
    a=max(0,a-n)
    m=min(12-n,b)
    t={('TJL',2005):[1154+e],('TJL',2015):[1154],
       ('TJL',2006):[1142]*n+[1142+e]*a+[1152-e]+[1154]*(14-a),
       ('TJL',2009):[1134+e]+[1142]*(m-1)+[1154]*(b-m),
       ('UM',2005):[1108-e],('UM',2006):[1109+e],
       ('UM',2009):[1109]*2,('UM',2015):[1109],
       ('UT',2012):[1092-2*e],('UT',2005):[1095-e]*(4 if kind=='limit' else 5),
       ('UT',2006):[1092-e]*5+[1095-e],('UT',2015):[1095-e]*4}
    for y,k in [(2012,2),(2014,1),(2017,2),(2019,1)]:
        t['UM',y]=[1108-2*e]*k
    if kind=='global':
        t['UT',2012]=[1092-e]
        t['UT',2005]=[1092-e]*4+[1096]
        t['UT',2006]=[1096]*6
        t['UT',2015]=[1096]*4
    return t

def matching(x,y):
    # Use ranks rather than threshold layers on these rational dates.
    d=lcm(len(x),len(y))
    a=sorted([v for v in x if v>0]*(d//len(x)),reverse=True)
    b=sorted([v for v in y if v>0]*(d//len(y)))
    overlap=max(len(a)+len(b)-d,sum(u>v for u,v in zip(a,b)))
    gap=F(sum(a)-sum(b),d)
    return gap,gap-F(sum(a[:overlap])-sum(b[:overlap]),d)

def example(g,separate,kind,e):
    t=exception_times(separate,kind,e)
    total={}
    num=focus=0
    qs=[]
    for s in SITES:
        x,c=cohort(s,g,separate)
        y,hidden={},{}
        for year,records in c.items():
            alt=iter(t.pop((s,year),[]))
            hidden[year]=[]
            for a,v in records:
                if not v:
                    h=next(alt,max(a+1,1400))
                    assert h>a
                    hidden[year].append(h)
            assert next(alt,None) is None
            y[year]=[a for a,v in records if v]+hidden[year]
        D=U=F()
        for year,arms in x.items():
            hist=Counter()
            for j,times in y.items():
                if j!=year:
                    for day in times:hist[day]+=F(1,len(times))
            acc=F()
            for q in sorted(hist):
                acc+=hist[q]
                if acc>=F(72,5):break
            assert acc-hist[q]<F(72,5)<=acc
            qs.append(q)
            late=sum(t0>q for t0 in hidden[year])
            num+=late
            if s=='TJL' and year in (2006,2009):focus+=late
            ref=[W(u,q) for u in y[year]]
            for j,records in enumerate(arms):
                k=3 if separate and s=='TJL' and year==2009 and j==0 else 0
                a=[]
                for day,v in records:
                    if not v and k:
                        a.append(H)
                        k-=1
                    else:a.append(W(day+1-v,q))
                assert not k
                diff,net=matching(a,ref)
                D+=diff/len(arms)
                U+=net/len(arms)
        total[s]=(D,U)
    assert not t
    return total,num,focus,qs

def totals(t):
    d,u=[sum(v)/12 for v in zip(*t.values())]
    assert d>0
    return d,u,u/d

def primal(g,st):
    # Since all orderings and difference signs are constant on (0,1/4),
    # scores in the limiting certificate are affine in epsilon there.
    design='stratified' if st else 'pooled'
    a=example(g,st,'limit',F(1,100))[0]
    b=example(g,st,'limit',F(1,200))[0]
    v={s:tuple(2*l-k for k,l in zip(a[s],b[s]))for s in SITES}
    D,U,r=totals(v)
    print('Real infimum',design,r,float(r))
    table=[]
    for kind in ('limit','global','focus'):
        t,n,f,qs=example(g,st,kind,F(1,1000))
        d,u,p=totals(t)
        if kind=='limit':
            assert r<p
            assert all(5*z==4*w+y for s in SITES for z,w,y in zip(t[s],v[s],b[s]))
        else:
            assert p<F(1,2)
            if kind=='focus':assert f==57+int(st)
            else:assert n==79
        table.append(dict(design=design,template=kind,epsilon='1/1000',D=d,U=u,ratio=p,
                          decimal='%.10f'%p,late_of_86=n,late_of_64=f,
                          thresholds=' '.join(map(str,qs))))
    proof=[]
    for s in SITES:
        eng=Calendar(s,g,st,r,v[s],real=True)
        cnt=eng.verify(True)
        assert not eng.bad
        proof.append(dict(design=design,site=s,infimum=r,limiting_D=D,limiting_U=U,
                    site_D=v[s][0],site_U=v[s][1],margin=v[s][1]-r*v[s][0],
                    **{k:cnt[k] for k in ('raw','surviving','zero_profiles','lattice',
                                         'remaining','branches','resolved')}))
    assert sum(v['margin'] for v in proof)==0
    # With a sufficiently small positive common shift there are no
    # left tags. A strictly positive gap in UM rules out attainment.
    a=Calendar('UM',g,st,r,v['UM'],real=True)
    a.lower=[{k:z for k,z in d.items() if k%2==0}for d in a.lower]
    a.target+=1
    a.verify(True)
    assert not a.bad
    print('UM, no left tags. Strict gap verified',dict(a.count))
    strict=dict(design=design,site='UM',scaled_target=a.target,
                scale=a.d*r.denominator,minimum_slack=F(1,a.d*r.denominator),
                no_left_codes=True,surviving=a.count['surviving'],
                zero_profiles=a.count['zero_profiles'],unresolved=len(a.bad))
    return table,proof,strict

def export_plan(g,st,kind,e):
    t=exception_times(st,kind,e)
    rows=[]
    for s in SITES:
        _,c=cohort(s,g,st)
        for y,group in c.items():
            special=iter(t.pop((s,y),[]))
            for j,a in enumerate((a for a,v in group if not v),1):
                value=next(special,max(a+1,1400))
                assert value>a
                rows.append(dict(design='stratified' if st else 'pooled',template=kind,
                     site=s,year=y,removed=j,last=a,imputed=value))
            assert next(special,None) is None
    assert not t and len(rows)==151
    return rows

def run():
    g=data()
    write(ROOT/'results'/'real_dates.csv',[row for st in (False,True)
        for kind in ('limit','global','focus') for row in export_plan(g,st,kind,F(1,1000))])
    table=[];proof=[];counts=[];gaps=[]
    for st in (False,True):
        a,b,gap=primal(g,st)
        gaps.append(gap)
        table.extend(a)
        proof.extend(b)
    write(ROOT/'results'/'no_left.csv',gaps)
    write(ROOT/'results'/'real_examples.csv',table)
    write(ROOT/'results'/'real_proof.csv',proof)
    for st in (False,True):
        for site in SITES:
            counts.extend(prove_site(g,site,st,real=True))
    lo=sum(CONT[False].values())+8*SLOPE-F(74,100)
    focus=sum(CONT[True].values())+F(111,10)
    assert lo>0 and focus>0
    print('Real margins on 12(2U-D)',lo,focus)
    write(ROOT/'results'/'real_count_proof.csv',counts)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertion checks required')
    run()
