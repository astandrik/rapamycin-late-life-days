"""Adversarial tests for tagged zeros, unequal masses and coalescing ages."""
from fractions import Fraction as F
from itertools import product,permutations,combinations_with_replacement
from functools import lru_cache
from bisect import bisect_left
from random import Random
from levels import LayerCell
from calendar_bound import Calendar
from inputs import ROOT,load,data

# Non-entry uses -1. A zero always denotes tagged entry in these tests.
@lru_cache(None)
def match(x,y):
    return min(sum(max(0,u)*int(v==-1)-max(0,v)*int(u==-1)
                   for u,v in zip(x,plan)) for plan in set(permutations(y)))
def tagged():
    rng=Random(151272)
    checked=0
    for i in range(400):
        n=rng.randint(2,4)
        h=3
        k=rng.randint(1,3)
        def sample():
            m=rng.randint(0,n)
            return tuple(sorted(rng.randint(-1,3)for _ in range(n-m)))
        def rows(t):return [(10+u,1)for u in t]+[(5,0)]*(n-len(t))
        xs=[sample() for j in range(k)]
        ys=sample()
        z=rng.randint(0,n-len(ys))
        f=tuple(sorted(rng.randint(0,h)for _ in range(n-z-len(ys))))
        opt=LayerCell([rows(a)for a in xs],rows(ys),10,n*k,h,left=True)
        cc={tuple(sorted(ys+(-1,)*z+v))for v in product(*(range(b,h+1) for b in f))}
        arms=[[tuple(sorted(a+u))for u in combinations_with_replacement(
                range(-1,h+1),n-len(a))]for a in xs]
        for r in (F(1,6),F(1,3),F(1,2),F(2,3),F(7,8)):
            def loss(a,b):
                gap=sum(max(0,u)for u in a)-sum(max(0,u)for u in b)
                return r.denominator*match(a,b)-r.numerator*gap
            ref=min(sum(min(loss(a,b) for a in x) for x in arms)for b in cc)
            assert ref==opt.optimize(z,f,r)[0]
            checked+=1
    # Same durations, different flags. Losing the tag changes U by one.
    for flag in (False,True):
        o=LayerCell([[(10,1)]],[(11,1)],10,1,3,left=flag)
        assert o.optimize(0,(),F(1,2))[-2:]==(-1,-1+flag)
    return checked

def unequal():
    # Equal control mass is required by the prefix exchange. Here the
    # columns have masses 9/10 and 1/10. They must each keep one date.
    x=(-1,)*9+(10,)
    def val(t):
        a,b=t
        return F(2*match(x,(a,)*9+(b,))-10+9*a+b,20)
    options={(a,b):val((a,b)) for a,b in product((1,10),(2,10))}
    assert min(options,key=options.get)==(10,2) and options[10,2]==F(-49,10)
    # With g(x)=min(1,x), the t=1 layer does not matter for equality.
    def faces(v,t):return (-F(1,2)*int(t<2),int(v>t)-F(1,2),F())
    for t in (0,1):
        sets=[]
        for v in (1,2):
            a=faces(v,t);sets.append({j for j,w in enumerate(a)if w==max(a)})
        assert bool(sets[0]&sets[1])==(t==0)

def coalescence():
    g=data()
    for st in (False,True):
        name='stratified' if st else 'pooled'
        r,=[a for a in load(ROOT/'results/real_proof.csv') if a['site']=='UM'and a['design']==name]
        u,=[a for a in load(ROOT/'results/real_examples.csv') if
           a['design']==name and a['template']=='limit']
        cuts=[F(j)for j in u['thresholds'].split()][4:8]
        assert cuts==[F(1107998,1000),1109,F(1107999,1000),1108]
        a=Calendar('UM',g,st,F(r['infimum']),(F(r['site_D']),F(r['site_U'])),True)
        q=(2215,2218,2215,2216);z=(0,0,0,0)
        result=a.screens(q,z)
        _,first,before,floor=result
        own=a.grid[bisect_left(a.grid,a.residual[0][2215])]
        assert (before[2216]-own)//a.w[0]==1
        assert (before[2216]-first[2215])//a.w[0]==0
        assert floor[0]==(0,)
        a.target+=1
        a.refine(q,z,result)
        assert len(a.bad)==1 and a.bad[0][0]==-1

if __name__=='__main__':
    print('Direct tagged-box comparisons',tagged())
    unequal();coalescence()
    print('Unequal masses, flat layer and two UM regressions passed')
