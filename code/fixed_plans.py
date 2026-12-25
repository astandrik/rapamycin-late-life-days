"""Two pairings fixed before completion, with identical entry tables.

All matching is within dose and site-year. For any completed calendar, the
two three-way distributions of (active tag, control tag, control score)
are identical. The active positive days assigned to those tags differ.
"""
from collections import Counter
from fractions import Fraction as F
from math import lcm
from inputs import ROOT,SITES,TEST,ARMS,H,W,data,load,mean,write

def build(a,c,lo,hi):
    d=lcm(len(a),len(c))
    def classify(seq):
        all_units=list(range(len(seq)))*(d//len(seq))
        yes=sorted((i for i in all_units if seq[i][1] and seq[i][0]>hi),
                   key=lambda i:(seq[i][0],i))
        maybe=[i for i in all_units if not seq[i][1] or
               (lo<seq[i][0]<=hi and seq[i][1])]
        no=[i for i in all_units if seq[i][1] and seq[i][0]<=lo]
        assert Counter(yes+maybe+no)==Counter(all_units)
        return yes,maybe,no
    X,V,O=classify(a)
    Y,J,P=classify(c)
    h=max(len(Y),len(X)+len(V)+len(Y)+len(J)-d)
    assert 0<len(Y)<=h<=min(len(X),len(Y)+len(J))
    b=h-len(Y)
    # The first h B slots are the only possible joint entrants.
    # The rest of the possible X entrants face guaranteed B non-entrants.
    y=Y+J[:b]+P+J[b:]
    assert len(V)+len(X)-h<=len(P)
    x0=X+V+O
    x1=X[::-1]+V+O
    assert len(x0)==len(y)==len(x1)==d
    for x in (x0,x1):
        assert Counter(x)==Counter(list(range(len(a)))*(d//len(a)))
    assert Counter(y)==Counter(list(range(len(c)))*(d//len(c)))
    for n,(i,j,k)in enumerate(zip(x0,x1,y,strict=True)):
        if i!=j:assert a[i][1] and a[i][0]>hi and a[j][1] and a[j][0]>hi
        if n<h:assert a[i][1] and a[j][1] and min(a[i][0],a[j][0])>hi
        elif not(c[k][1] and c[k][0]<=lo):
            assert a[i][1] and a[i][0]<=lo and a[j][1] and a[j][0]<=lo
    def bounds(q):
        known_y=sum(W(c[k][0],q)for k in Y)
        low=sum(W(a[i][0],q) for i in x0[:h])-known_y
        high=sum(W(a[i][0],q)for i in x1[:h])-known_y-H*b
        return F(low,d),F(high,d)
    bounds_list=[bounds(q)for q in range(lo,hi+1)]
    return (Counter(zip(x0,x1,y)),d,F(len(Y),d),F(h,d),
            max(u for u,v in bounds_list),min(v for u,v in bounds_list))

def run():
    records=data()
    rows=[];plans=[]
    terms=[]
    cells=load(ROOT/'results/cells.csv')
    assert len(cells)==12
    for v in cells:
        s,yr=v['site'],int(v['year'])
        lo,hi=int(v['qlo']),int(v['qhi'])
        for k in ARMS[yr]:
            a=records[s,yr,k];c=records[s,yr,'Control']
            triplets,d,small,big,low,high=build(a,c,lo,hi)
            rows.append(dict(site=s,year=yr,arm=k,N=d,minimum_mass=small,maximum_mass=big,
                         upper_K_first=low,lower_K_second=high))
            for (x0,x1,y),v0 in sorted(triplets.items()):
                plans.append(dict(site=s,year=yr,arm=k,control_index=y+1,
                    active_first=x0+1,active_second=x1+1,units=v0))
            terms.append(tuple(w/(12*len(ARMS[yr]))for w in (small,big,low,high)))
    values=tuple(map(sum,zip(*terms)))
    m,M,l,u=values
    assert 0<m<=M and l<0<u
    print('Joint mass range enclosed by',m,M,'signed joint days separated by',l,u)
    print('Conditional means',float(l/M),float(u/M))
    write(ROOT/'results/fixed_plans.csv',rows)
    write(ROOT/'results/fixed_pairs.csv',plans)
if __name__=='__main__':run()
