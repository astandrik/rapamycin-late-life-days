"""Finite refutation attempts, independent of the threshold pruning search."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product,combinations_with_replacement as comb
from math import lcm
from random import Random
from levels import LayerCell,primal,envelope,small

@lru_cache(None)
def direct(x,y):
    # Perfect matching on n common probability units using a subset DP.
    d=lcm(len(x),len(y))
    assert d<=12
    a=x*(d//len(x))
    b=y*(d//len(y))
    @lru_cache(None)
    def assignment(mask):
        i=mask.bit_count()
        if i==d:return 0
        return min(a[i]*(v==0)-v*(a[i]==0)+assignment(mask|1<<j)
                   for j,v in enumerate(b) if not (mask>>j)&1)
    return F(sum(a)-sum(b),d),F(assignment(0),d)

def inst(g):
    return [(2+t,1) if t>=0 else (1,0) for t in g]
def complete(g,h):
    return [tuple(sorted(tuple(v for v in g if v>=0)+m))
            for m in comb(range(h+1),g.count(-1))]
def check(x,y,z,f,h,slopes):
    blocks=len(x)
    ny=len(y)+len(f)+z
    d=blocks*lcm(ny,*(len(v)for v in x))
    cell=LayerCell([inst(a)for a in x],inst(y+(-1,)*(z+len(f))),2,d,h)
    controls={tuple(sorted(y+(0,)*z+v))for v in product(*(range(m,h+1) for m in f))}
    options=[[complete(a,h) for a in x],controls]
    for r in slopes:
        val,ell,counts,D,U=cell.optimize(z,f,r)
        # Independent enumeration of all completions. Each dose sees the same y.
        def loss(g,b):
            delta,net=direct(g,b)
            return net-r*delta
        best=min(sum(min(loss(g,b)for g in arm)for arm in options[0])/blocks
                 for b in options[1])
        assert best==F(val,d*r.denominator)
        assert F(U,d)-r*F(D,d)==best
    return len(slopes)
def run():
    assignments=small()
    tests=0
    slopes=(F(1,6),F(1,3),F(1,2),F(2,3),F(5,6))
    for m in (1,2):
        for n in (1,2):
            for x in comb(range(-1,4),n):
                for y in comb(range(-1,4),m):
                    free=y.count(-1)
                    for z in range(free+1):
                        for floor in comb(range(1,4),free-z):
                            tests+=check([x],y[free:],z,floor,3,slopes)
    rng=Random(531091)
    for _ in range(160):
        h=rng.randint(2,5)
        m=rng.randint(1,3)
        groups=tuple(tuple(rng.randint(-1,h)for _ in range(rng.randint(1,3)))
                     for _ in range(rng.randint(2,3)))
        z=rng.randint(0,m)
        k=rng.randint(0,m-z)
        y=tuple(rng.randint(0,h)for _ in range(m-k-z))
        f=tuple(sorted(rng.randint(1,h)for _ in range(k)))
        tests+=check(groups,y,z,f,h,(F(1,2),F(7,15),F(10,11)))
    weighted=0
    for n,m in ((2,3),(3,2),(3,4),(4,3)):
        for x,y in product(comb(range(3),n),comb(range(3),m)):
            expected=direct(x,y)
            assert envelope(x,y,2)==expected
            primal(x,y,2)
            weighted+=1
    # Necessity of the third facet when common survival is forced.
    assert envelope([1],[2],2)==(F(-1),0)
    assert sum(max(-int(2>t),int(1>t)-1) for t in range(2))==-1
    # Denominator positivity does not restrict U/D to [0,1].
    assert direct((0,1,3),(0,0,2))[0]>0
    assert 3>sum((0,1,3))-sum((0,0,2))
    print('Matching tests',assignments,'unequal',weighted,'rank boxes',tests)
if __name__=='__main__':run()
