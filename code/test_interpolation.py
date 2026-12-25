"""Boundary tests of cap interpolation. All counts are exact integers."""
from fractions import Fraction as Q
from itertools import product

def duration(t,q,h):return max(0,min(h,t-q))
def sweep(n):
    # Coordinates are multiples of 1/n, reference days fixed at integers.
    # An average over all n shifts represents the continuous integral.
    cases=0
    missed=0
    for m in (0,1,2,3):
        for q,h in product(range(2*n+1),range(m*n,(m+1)*n)):
            qv=[(q+s)//n for s in range(n)]
            hv=[-((-h+s)//n) for s in range(n)]
            assert sum(qv)==q and sum(hv)==h
            assert set(hv)<={m,m+1}
            for t in range(5*n+1):
                projected=sum(duration((t+s)//n,qv[s],hv[s])for s in range(n))
                truth=duration(t,q,h)
                if t%n==0 or t-q<=m*n:
                    assert projected==truth
                    cases+=1
                else:
                    # Beyond a last cut q_max=q+m, endpoint mixing
                    # recovers the mean. Rounding the raw late time need not.
                    assert m*n<=truth<=h
                    if h>m*n:
                        w=Q(truth-m*n,h-m*n)
                        assert (1-w)*m*n+w*sum(hv)==truth
                    missed+=int(projected!=truth)
    return cases,missed

def failure(m,h,u):
    # Five cells with relative weights (10,10,1,3,1/4). First two
    # calibrate each other at the 90th percentile. Arms are deterministic.
    c1=[0]*8+[u,m+1];c2=[0]*9+[2*m+1]
    q1=sorted(c2)[8];q2=sorted(c1)[8]
    assert q1==0 and q2==min(u,m+1)
    U=D=Q()
    for left,controls,q,w in ((0,c1,q1,10),(0,c2,q2,10),(2*m+1,[m],0,1),
                            (2*m+1,[0],0,3),(1,[0],0,Q(1,4))):
        x=duration(left,q,h)
        for t in controls:
            y=duration(t,q,h)
            U+=Q(w,len(controls))*(x*(t<=q)-y*(left<=q))
            D+=Q(w,len(controls))*(x-y)
    assert D>0
    oracle=min(u,h)+min(2*m+1-q2,h)
    assert 2*U-D==h+m+Q(1,4)-oracle
    return 2*U-D

def interior():
    # Verify the order-preserving maps on representative rational grids.
    checked=0
    for m in (0,1,3):
        for j in range(2,9):
            h=Q(10*m+j,10)
            a=m+Q(1,10);b=m+Q(9,10);lam=(h-a)/(b-a)
            def phi(t,h1):
                n=t.__floor__();f=t-n
                src=m+1-h;dst=m+1-h1
                return n+(f*dst/src if f<=src else dst+(f-src)*(1-dst)/(1-src))
            for q in (Q(3*i,14)for i in range(12)):
                for t in [Q(k,7)for k in range(7*(m+3))]:
                    if t.denominator!=1 and t>q+m:continue
                    qa=phi(q,a);qb=phi(q,b)
                    u=duration(phi(t,a),qa,a)
                    v=duration(phi(t,b),qb,b)
                    assert (1-lam)*u+lam*v==duration(t,q,h)
                    assert (phi(t,a)>qa)==(t>q)==(phi(t,b)>qb)
                    checked+=1
    # A nonintegral external cutoff invalidates the unrestricted claim.
    value=lambda h: Q(1,2)-min(h,Q(3,2))
    assert 2*value(Q(3,2))<value(1)+value(2)
    # The same variable cannot be scored in one block and calibrate
    # another independently of the span test. A split would hide the kink.
    def relaxed(h):
        # Both terms are affine between consecutive knots, and the
        # sum is constant on u >= 3 when 1 <= h <= 2.
        knots=(1,h,3-h,3)
        direct=min(-duration(u,0,h)-duration(3,u,h)for u in knots)
        assert direct==-min(2*h,Q(3))
        return direct
    assert [relaxed(x)for x in (1,Q(3,2),2)]==[-2,-3,-3]
    assert 2*relaxed(Q(3,2))<relaxed(1)+relaxed(2)
    return checked

def run():
    print('Fractional-map checks',interior())
    checks=[sweep(n)for n in (2,3,4,5,7,11)]
    assert all(z>0 for k,z in checks)
    # A positive integer-width statement need not extend to real widths
    # if an unknown scored date is also a cut for another observation.
    count=0
    for m in range(1,13):
        for i in range(23):
            h=m+Q(i,22)
            vals=[failure(m,h,m+Q(j,22))for j in range(33)]
            assert min(vals)==h+m+Q(1,4)-min(2*h,2*m+1)
            if i in (0,11,22):
                assert min(vals)==(Q(-1,4)if i==11 else Q(1,4))
            count+=len(vals)
    print('Rounding identities',sum(x for x,y in checks),
          'negative controls for naive late projection',sum(y for x,y in checks),
          'five-cell cases',count)
if __name__=='__main__':run()
