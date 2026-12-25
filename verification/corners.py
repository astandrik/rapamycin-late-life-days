"""Independent exact tests of the tagged simplexes in the attainment criterion.

M=2 missing dates u,v in [0,2]. Cell one uses v as its cut and u
as a scored control. Cell two reverses these roles. Each control series
also has a fixed second record. Each arm has two equal-mass atoms.
A third, constant cell keeps D positive. The pairing vertices are
the possible independent permutations in each of the first two cells.
"""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import product

def groups(points):
    ints=tuple(int(t)for t in points)
    fractions=[t-p for t,p in zip(points,ints)]
    values=sorted(set(fractions)-{0})
    return ints,tuple(0 if not x else values.index(x)+1 for x in fractions)
def put(cell,fractions):
    ints,ranks=cell
    return tuple(a+(fractions[j-1] if j else 0)for a,j in zip(ints,ranks))
def vec(t,tag,model,swap):
    u,v=t; ut,vt=tag
    D=F(6);U=F(6)  # Two copies of a constant 3 vs 0, unnormalized.
    for i,(cut,ct,b,bt) in enumerate(((v,vt,u,ut),(u,ut,v,vt))):
        a,a1,fixed=model[i]
        if swap[i]:a,a1=a1,a
        for left,right,flag in ((a,b,bt),(a1,fixed,fixed)):
            x=max(0,min(3,left-cut))
            y=max(0,min(3,right-cut))
            D+=x-y
            U+=x*(flag<=ct)-y*(left<=ct)
    assert D>0
    return D,U
def run():
    plans=list(product((False,True),repeat=2))
    # Each weak order class has a representative on the step 1/3 grid.
    G={groups(t)for t in product([F(i,3)for i in range(7)],repeat=2)}
    refined={groups(t)for t in product([F(i,11)for i in range(23)],repeat=2)}
    assert G==refined
    tests=Counter()
    for model in product(((0,4,0),(1,4,0),(2,5,1),(1,3,1),(1,4,2)),repeat=2):
        opt=None;hits=defaultdict(list)
        for cell in G:
            m=max(cell[1])
            ref=put(cell,[F(i+1,3)for i in range(m)])
            corners=[put(cell,[0]*j+[1]*(m-j))for j in range(m+1)]
            for swap in plans:
                values=[vec(z,ref,model,swap)for z in corners]
                best=min(u/d for d,u in values)
                D,U=vec(ref,ref,model,swap)
                assert best<=U/D
                assert (best==U/D)==all(u==best*d for d,u in values)
                opt=best if opt is None else min(best,opt)
                hits[best].append(best==U/D)
                f=[F(2*i+1,7)for i in range(m)]
                p=put(cell,f)
                weights=[b-a for a,b in zip([0]+f,f+[1])]
                assert vec(p,p,model,swap)==tuple(sum(w*j for w,j in zip(weights,g))
                                                   for g in zip(*values))
                tests['simplexes']+=1
        tests['attained' if any(hits[opt])else 'open']+=1
    # Nonattainment with one missing control. At the true zero the ratio
    # is one. Approaching it from above gives infimum 1/3, never attained.
    for k in range(1,151):
        u=F(1,k)
        assert F(1,3)<1/(3-u)<=F(1,2)
        assert (1/(3-u)-F(1,3))==u/(9-3*u)
    assert tests['open']>0 and tests['attained']>0
    print('Two missing dates in reciprocal roles, ordered cells',len(G),dict(tests))
if __name__=='__main__':run()
