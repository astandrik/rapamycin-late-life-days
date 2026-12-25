"""A short two-anchor certificate, independent of the main optimization code.

Uses fixed charges at 120 for all cells and one cross-age constraint.
The penalty includes the right endpoint in the rounded upper bound.
"""
from simple_bound import ROOT,TARGET,COEFFICIENTS,records,domain
from fractions import Fraction as F
from math import lcm
from collections import Counter
import csv

def prices(x,y,q,tag):
    n,m=len(x),len(y)
    d=lcm(n,m)
    p=d//n;u=d//m
    X=[min(120,max(t-q,0))for t,e in x if e]
    Y=[min(120,t-q)for t,e in y if e and t>=q+1-int(tag)]
    mx=n-len(X)
    my=sum(1-e for _,e in y)
    # Price uses the pair inequality at h=120. It need not be optimal.
    def dual(a):
        left=sum(2*min(a,w)-w for w in X)+mx*min(0,2*a-120)
        right=sum(w-2*max(w,a)for w in Y)-my*max(2*a,120)
        return p*left+u*right
    tax=sum(weight*sum(t-q-120 for t,e in arm if e and q+120<t<=q+150)
            for arm,weight in [(x,p),(y,u)])
    hmax,price=max((dual(a),a)for a in set([60,120]+X+Y) if a>=60)
    dmin=p*sum(X)-u*(sum(Y)+120*my)
    return F(hmax-tax,d),F(dmin-tax,d),price

def run():
    g=records()
    out=[];tot=[];dtot=[]
    for site in COEFFICIENTS:
        costs=[];ds=[];before=[];through=[]
        for y in TARGET:
            left,right=domain(g,site,[y])
            x=g[site,y,False];b=g[site,y,True]
            assert all(t<left for t,e in x+b if not e)
            residual=Counter()
            for (s,j,z),arm in g.items():
                if s==site and j!=y and z:
                    for t,e in arm:
                        if e:residual[t]+=F(1,len(arm))
            def need(day):
                return F(72,5)-sum(w for t,w in residual.items()if t<=day)
            cp={};dd={};bef={};aft={}
            for q in range(left,right+1):
                for tag in ((False,True)if q!=left else(False,)):
                    tick=2*q-int(tag)
                    cp[tick],dd[tick],pr=prices(x,b,q,tag)
                    bef[tick]=need(q-1)+F(sum(1-e for _,e in b),len(b))
                    aft[tick]=need(q-int(tag))
                    out.append(dict(site=site,year=y,cut=q,from_below=int(tag),price=pr,
                                    lower_G_less_penalty=cp[tick],lower_D_less_penalty=dd[tick]))
            costs.append(cp);ds.append(dd);before.append(bef);through.append(aft)
        dtot.append(sum(min(row.values())for row in ds))
        if site!='UT':
            tot.append(sum(min(row.values())for row in costs))
        else:
            # Only UT 2005/2009 use a pairwise test. Equal projected
            # cuts are allowed, whatever their unobserved internal order.
            def ok(a,b):
                if a==b:return True
                if a<b:return through[0][a]<before[2][b]
                return through[2][b]<before[0][a]
            pair=min(i+j for a,i in costs[0].items()for b,j in costs[2].items()if ok(a,b))
            tot.append(pair+min(costs[1].values())+min(costs[3].values()))
    C=sum(tot)/12;E=sum(dtot)/12
    assert C==F(84691,1033344) and E==F(49551389,3788928)
    print('Chord, site sums',*[str(z)for z in tot])
    print('Two-anchor lower constants',C,E)
    with (ROOT/'results/simple_bound.csv').open()as f:
        small=[F(v['per_day'])for v in csv.DictReader(f) if v['reference_years']=='16']
    assert len(small)==120 and 120*min(small)>=C
    with (ROOT/'results/windows.csv').open()as f:
        days=[120*F(v['main_D_floor'])/int(v['cap'])for v in csv.DictReader(f) if int(v['cap'])<=120]
    assert len(days)==480 and min(days)>=E
    for name,label in [('pooled_proof','ratio'),('stratified_proof','ratio'),('real_proof','infimum')]:
        with (ROOT/'results'/(name+'.csv')).open() as f:
            for row in csv.DictReader(f):
                r=F(row[label])
                assert 0<r<F(1,2) and (C+(1-2*r)*E)/48>F(115,10000)
    with (ROOT/'results/chord.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(out)
if __name__=='__main__':run()
