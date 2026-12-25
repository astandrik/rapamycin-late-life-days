"""Post hoc check omitting 2009 from both training and scoring, at 150 days."""
from collections import Counter
from fractions import Fraction as F
from inputs import ROOT,SITES,YEARS,ARMS,TEST,W,mean,write,data
from real_days import matching
from independent import AlternativeCalendar
from simple_bound import domain,records

def rebuild(g,s,epsilon):
    def complete(y,j,last):
        if s=='TJL':
            if y==2005:return 1136
            if (y==2006 and j<20) or y==2015:return 1136-epsilon
        if s=='UM':
            if y==2004 and j<9:return 1110-2*epsilon
            if y in TEST:return 1110-epsilon
        if s=='UT':
            if y not in TEST and last<1086:return 1086-3*epsilon
            if y==2006:return 1086-2*epsilon
            if (y==2005 and j<3) or y==2015:return 1086-epsilon
        return 2000
    ydates={}
    for y in YEARS:
        if y==2009:continue
        grp=g[s,y,True]
        v=[t for t,e in grp if e]
        for j,t in enumerate(t for t,e in grp if not e):
            z=complete(y,j,t)
            assert z>t
            v.append(z)
        ydates[y]=v
    return ydates

def run():
    g=records()
    scores=[];bounds=[]
    for s in SITES:
        # Separate trial of three one-sided targets. There are 15 reference years.
        obj=AlternativeCalendar(s,False,False,'omit')
        results=obj.review()
        assert not obj.bad and results['miss']==0
        obj.cost.cache_clear()
        bounds.append({'TJL':F(-1131,100),'UM':F(341,10),'UT':F(-2184,100)}[s])
        assert F(obj.threshold,obj.d)>=bounds[-1]
        filled=rebuild(g,s,F(1,1000))
        for y in (2005,2006,2015):
            x=g[s,y,False];z=g[s,y,True]
            lo,hi=domain(g,s,(y,2009))
            def score(q):
                return (mean(W(t,q)for t,e in x)-mean(W(t,q)if e else 150 for t,e in z),
                        mean(W(t,q)if e else 150 for t,e in x)-mean(W(t,q)for t,e in z))
            vals=[score(q)for q in range(lo,hi+1)]
            cm=Counter()
            for year,v in filled.items():
                if year!=y:
                    for t in v:cm[t]+=F(1,len(v))
            assert sum(cm.values())==15
            r=F(27,2)
            for q in sorted(cm):
                r-=cm[q]
                if r<=0:break
            assert lo<=q<=hi and r+cm[q]>0
            av=[W(t+1-e,q) for t,e in x]
            bv=[W(t,q) for t in filled[y]]
            d,u=matching(av,bv)
            scores.append(dict(site=s,year=y,nx=len(x),ny=len(z),q_min=lo,q_max=hi,
                               D_floor=min(k for k,l in vals),D_ceil=max(l for k,l in vals),
                               integer_site_G_bound=bounds[-1],example_q=q,D_example=d,U_example=u))
    d0,d1,d,u=[mean(a[t]for a in scores) for t in ('D_floor','D_ceil','D_example','U_example')]
    m=sum(bounds)/9
    assert (d0,d1,m,2*u-d)==(F(5856701,355212),F(48985279,1420848),
        F(19,180),F(-1445981,35521200))
    assert sum(v['nx']for v in scores)==424 and sum(v['ny']for v in scores)==848
    print('Omitting 2009, D outer endpoints',d0,d1,'integer G bound',m,'real example G',2*u-d)
    write(ROOT/'results/omit2009.csv',scores)
if __name__=='__main__':run()
