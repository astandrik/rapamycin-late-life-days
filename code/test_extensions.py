"""Post-review adversarial checks on sample selection and window transitions."""
from bisect import bisect_right,bisect_left
from itertools import accumulate,combinations,product
from fractions import Fraction as F
from math import lcm
from copy import copy
from inputs import ROOT,SITES,TEST,YEARS,ARMS,W,H,data,load
from late_days import trio
from levels import LayerCell
from calendar_bound import Calendar,cohort
from landmark import graph_min
from window_path import all_scores,N

def direct_score(doses,ctrl,tick,real,z=0):
    # Keep one choice per animal. All possible sums at the cap are
    # enumerated, irrespective of the order of the active doses.
    q=(tick+1)//2
    left=tick%2
    d=lcm(len(ctrl),*(len(row)*len(doses) for row in doses))
    mass={0}
    def totals(group,w):
        known=sorted(t-q for t,e in group if e and t>q-left)
        a=[w*(len(known)-bisect_right(known,j))for j in range(H)]
        return a,w*len(known)
    A=[0]*H;p=0
    for arm in doses:
        w=d//(len(arm)*len(doses))
        for t,e in arm:
            if not e:mass|={k+w for k in mass}
        tail,alive=totals(arm,w)
        A=[k+j for k,j in zip(A,tail)];p+=alive
    w=d//len(ctrl)
    fixed,s=totals(ctrl,w)
    missing=sum(not e for t,e in ctrl)
    assert 0<=z<=missing
    s+=w*(missing-z)
    best=None
    for j in range(missing-z+1):
        # j at cap, the others at their earliest possible positive score.
        B=[b+w*(j if real or i>0 else missing-z)for i,b in enumerate(fixed)]
        switches=[-y-max(x-s,p-d)for x,y in zip(A,B)]
        acc=[0]+list(accumulate(switches))
        offset=-sum(A)-sum(B)
        def value(k):
            m=bisect_left(switches,k)
            return offset+(2*m-H)*k-2*acc[m]
        opt=min(value(k)for k in mass)
        best=opt if best is None else min(best,opt)
    return F(best,d)

def ages(rows):
    table=load(ROOT/'results'/'landmark.csv')
    checks=0;extras=[]
    for real,flex in product((False,True),repeat=2):
        row,=[v for v in table if (v['times']=='real')==real and (v['gates']=='variable')==flex]
        total=grid_total=F();um_base=um_zero=um_positive=None
        for s in SITES:
            obj=Calendar(s,rows,False,F(1,2),(0,0),real)
            xs,c=cohort(s,rows,True)
            minima=[];one=[]
            for i,y in enumerate(TEST):
                q0=600 if y in (2005,2015) else 270
                low={};high={}
                # Generate all 61 explicit recording patterns and deduplicate.
                sets=set()
                for q in (range(q0-30,q0+31)if flex else [q0]):
                    sets.add(tuple(tuple((d,e)for d,e in arm if d>q)for arm in [*xs[y],c[y]]))
                for selection in sets:
                    b=selection[-1];arms=selection[:-1]
                    f=lcm(*map(len,arms))
                    clones=sum((list(a)*(f//len(a))for a in arms),[])
                    for t in obj.windows[i]:
                        price=direct_score(arms,b,t,real)
                        o=LayerCell([clones],b,(t+1)//2,lcm(len(b),len(clones)),left=bool(t%2))
                        v=F(o.optimize(0,(obj.min_day,)*o.m,F(1,2))[0],o.d)
                        assert price==v,(real,s,y,t,v,price)
                        checks+=1
                        low[t]=min(low.get(t,v),v)
                        if s=='UM'and real and flex:
                            assert o.m==obj.m[i] and o.m>0
                            alt=direct_score(arms,b,t,real,1)
                            high[t]=min(high.get(t,alt),alt)
                minima.append(low);one.append(high)
            val=graph_min(obj,minima)
            total+=val
            # Independent grid generation, removing both years. Use the
            # original recursion and filter only the few low cost candidates.
            strong=graph_min(obj,minima,True)
            grid_total+=strong
            grid={}
            for i,j in combinations(range(4),2):
                g={0}
                for year in YEARS:
                    if year in (TEST[i],TEST[j]):continue
                    for t,e in c[year]:
                        if not e:g|={v+obj.d//len(c[year])for v in g}
                grid[i,j]=grid[j,i]=sorted(g)
            def feasible(q):
                for i,x in enumerate(q):
                    for j,y in enumerate(q):
                        if x<y:
                            g=grid[i,j]
                            k=bisect_left(g,obj.before[j][y])-1
                            if k<0 or g[k]+obj.w[j]*obj.m[j]<obj.residual[i][x]:return False
                return True
            obj.target=strong+F(1,lcm(*(p.denominator for m in minima for p in m.values())))
            assert min(v for q,v in obj.surviving(minima)if feasible(q))==strong
            if s=='UM'and real and flex:
                um_base=val
                z=copy(obj);z.m=(0,0,0,0)
                um_zero=graph_min(z,minima)
                um_positive=min(graph_min(obj,[one[j]if i==j else m for j,m in enumerate(minima)])
                                for i in range(4))
        assert total/12==F(row['lower_2U_D']) and grid_total/12==F(row['other_year_grid'])
        if real and flex:
            alternatives=[(total-um_base+v)/12 for v in (um_zero,um_positive)]
            assert min(alternatives)==F(11182433272912039,119959773849336960)
            assert grid_total/12>min(alternatives)>total/12
            print('UM split with zero or positive early count',*[float(v)for v in alternatives])
    print('PASS eligibility prices without splitting active animals',checks)

def sweep(rows):
    n=0
    for s,st,real in product(SITES,(False,True),(False,True)):
        x,y=cohort(s,rows,st)
        for yr in TEST:
            arms=x[yr];b=y[yr]
            d=len(arms)*lcm(len(b),*map(len,arms))
            low,q,high=trio(s,yr);other=trio(s,yr,'ref13')
            tags=[(q,False),(low,False),(high,False),(other[1],False)]
            if real:
                left=next((t for t,e in b if e and low<t<=high),None)
                if left:tags.append((left,True))
            for t,left in set(tags):
                model=LayerCell(arms,b,t,d,h=N,left=left)
                v,_=all_scores(model,int(not real))
                for h in (1,30,120,138,139,140,141,142,150,156,157,158,159,160,161,300):
                    f=LayerCell(arms,b,t,d,h=h,left=left)
                    val=F(f.optimize(0,(int(not real),)*f.m,F(1,2))[0],d)
                    assert val==v[h-1]
                    n+=1
    print('PASS direct price checks at selected widths',n)
if __name__=='__main__':
    g=data()
    ages(g);sweep(g)
