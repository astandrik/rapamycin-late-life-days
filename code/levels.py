"""Sharp, simultaneous one-sided contribution at a fixed threshold.

Inputs and output use the integer mass grid (denominator d).
A shifted-day value of zero means no entry into the window.
"""
from bisect import bisect_right
from itertools import combinations_with_replacement,permutations,product
from collections import Counter
from math import lcm
from fractions import Fraction as F
from inputs import H

def tails(values,h,scale):
    x=sorted(values)
    return [(len(x)-bisect_right(x,j))*scale for j in range(h)]


def envelope(x,y,h=H):
    d=lcm(len(x),len(y))
    a=tails(x,h,d//len(x)); b=tails(y,h,d//len(y))
    vals=[max(-j,i-b[0],a[0]-d) for i,j in zip(a,b)]
    return F(sum(a)-sum(b),d),F(sum(vals),d)


def primal(x,y,h=H):
    """Construct a single coupling minimizing every layer; preserve ties."""
    d=lcm(len(x),len(y))
    f=sorted([i for i in x if i>0]*(d//len(x)),reverse=True)
    g=sorted([j for j in y if j>0]*(d//len(y)))
    a,b=len(f),len(g)
    k=max(0,a+b-d,sum(u>v for u,v in zip(f,g)))
    z=list(zip(f[:k],g[:k]))+[(u,0) for u in f[k:]]+[(0,v)for v in g[k:]]
    z.extend([(0,0)]*(d-len(z)))
    assert Counter(u for u,v in z)==Counter(list(x)*(d//len(x)))
    assert Counter(v for u,v in z)==Counter(list(y)*(d//len(y)))
    orig=tails(x,h,d//len(x)); ctrl=tails(y,h,d//len(y))
    pos=tails([u for u,v in z if v==0],h,1)
    neg=tails([v for u,v in z if u==0],h,1)
    assert all(p-n==max(-b,a-ctrl[0],orig[0]-d)
               for p,n,a,b in zip(pos,neg,orig,ctrl,strict=True))
    return Counter(z),d


class LayerCell:
    """Adverse completion in a relaxed rank box.

    xgroups are lists of (recorded day, 0/1). In each group all missing
    X are free in [0,H]. Controls are common to every comparison.
    left marks a true cutoff just below its projected integer. A crossing
    may then have projected duration zero while retaining a positive flag.
    """
    def __init__(self,xgroups,y,q,d,h=H,left=False):
        self.h,self.d,self.q=h,d,q
        assert d%(len(y)*len(xgroups))==0
        self.yunit=d//len(y)
        self.m=sum(1-e for _,e in y)
        self.base=tails([max(0,t-q) for t,e in y if e],h,self.yunit)
        assert all(t<q for t,e in y if not e)
        self.fixed_p=sum(1 for t,e in y if e and t>=q+(not left))*self.yunit
        self.arms=[]
        for values in xgroups:
            assert d%(len(values)*len(xgroups))==0
            assert all(t<q for t,e in values if not e)
            u=d//len(values)
            a=tails([max(0,t-q) for t,e in values if e],h,u)
            self.arms.append((a,sum(1 for t,e in values if e and t>=q+(not left))*u,sum(a),len(values)-sum(e for t,e in values),u))
        self.cache={}

    def optimize(self,z,floors,r):
        # z controls end at/before q. For the rest the lower endpoints
        # are sorted, and the common upper endpoint is h. A zero lower
        # endpoint is tagged as a crossing in the real-time relaxation.
        key=(z,tuple(floors),r)
        if key in self.cache:
            return self.cache[key]
        d,h=self.d,self.h
        assert len(floors)+z==self.m and all(0<=v<=h for v in floors)
        assert list(floors)==sorted(floors)
        n,e=r.numerator,r.denominator
        assert 0<n<e
        ix=n*h//e
        p=self.fixed_p+self.yunit*len(floors)
        b=[t+self.yunit*len(floors) for t in self.base]
        # The ordered levels are descending by construction.
        parts=[([max(t-p,pa-d) for t in a],sx,m,u) for a,pa,sx,m,u in self.arms]
        best=None
        for ell in range(len(floors)+1):
            if ell:
                for i in range(floors[ell-1],h):
                    b[i]-=self.yunit
            sb=sum(b)
            opt=[]
            for w,sx,m,u in parts:
                # k missing first-arm rows at h. A minimum is at one of
                # the two lattice neighbours of the slope switch.
                left=-(w[ix]+b[ix])//u
                ks=sorted({min(m,max(0,left)),min(m,max(0,left+1))})
                def score(k):
                    offset=u*k
                    gap=sx+h*offset-sb
                    net=sum(max(-y,v+offset) for y,v in zip(b,w))
                    return e*net-n*gap,k,gap,net
                opt.append(min(map(score,ks)))
            total=sum(t[0] for t in opt)
            if best is None or total<best[0]:
                best=(total,ell,tuple(t[1] for t in opt),sum(t[2] for t in opt),sum(t[3] for t in opt))
        val,ell,counts,gap,net=best
        f=len(parts)
        assert val%f==gap%f==net%f==0
        out=(val//f,ell,counts,gap//f,net//f)
        self.cache[key]=out
        return out

def small():
    cases=0
    for n in range(1,5):
        choices=list(combinations_with_replacement(range(4),n))
        for x,y in product(choices,repeat=2):
            _,goal=envelope(x,y,3)
            best=min(sum(a*(b==0)-b*(a==0) for a,b in zip(x,v))
                     for v in set(permutations(y)))
            assert F(best,n)==goal
            primal(x,y,3)
            cases+=1
    return cases

if __name__=='__main__':
    print('Full assignment checks',small())

