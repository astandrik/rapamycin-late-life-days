"""Exact use of shared controls. All numeric comparisons are over integers."""
from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm,prod
from inputs import SITES,YEARS,TEST,ARMS,H,W,data,load,write,ROOT
from levels import LayerCell,primal,envelope

def possible(weights):
    res={0}
    for w,freq in Counter(weights).items():
        res={x+j*w for x in res for j in range(freq+1)}
    return sorted(res)

def cohort(site,rows,strata):
    arms={}
    for y in TEST:
        g=[list(rows[site,y,k]) for k in ARMS[y]]
        arms[y]=g if strata else [sum(g,[])]
    control={y:rows[site,y,"Control"] for y in YEARS}
    return arms,control

def witness(rows,strata,plan=None,delta=1,late=None):
    late={} if late is None else late
    dates=defaultdict(list)
    for v in (load(ROOT/'inputs/candidate.csv') if plan is None else plan):
        dates[v["site"],int(v["year"])].append((int(v["last"]),int(v["imputed"])))
    totals={}; details=[]
    for s in SITES:
        arms,controls=cohort(s,rows,strata)
        yt={}
        for yr,times in controls.items():
            missing=iter(dates[s,yr])
            vals=[]
            for day,event in times:
                if not event:
                    last,replacement=next(missing)
                    assert day==last and replacement>=day+delta
                    day=replacement
                vals.append(day)
            assert next(missing,None) is None
            yt[yr]=sorted(vals)
        st=su=F()
        for y in TEST:
            def cdf(q):
                return sum(F(bisect_right(v,q),len(v)) for a,v in yt.items() if a!=y)
            lo,hi=0,max(map(max,yt.values()))
            target=F(72,5)
            while hi>lo+1:
                q=(lo+hi)//2
                if cdf(q)<target:lo=q
                else:hi=q
            q=hi
            assert cdf(q-1)<target<=cdf(q)
            b=[W(t,q) for t in yt[y]]
            k=len(arms[y])
            for idx,a in enumerate(arms[y]):
                nh=late.get((s,y,idx),0)
                assert 0<=nh<=sum(1-e for _,e in a)
                x=[W(t,q) for t,e in a if e]+[H]*nh
                x+=[W(t+delta,q) for t,e in a if not e][nh:]
                gap,net=envelope(x,b)
                planxy,d=primal(x,b)
                assert F(sum(c*(u-v) for (u,v),c in planxy.items()),d)==gap
                assert F(sum(c*(u*(v==0)-v*(u==0)) for (u,v),c in planxy.items()),d)==net
                details.append(dict(site=s,year=y,arm=ARMS[y][idx] if k>1 else "combined",
                    q=q,removed_at_cap=nh,reference_before=str(cdf(q-1)),reference_at=str(cdf(q)),
                    D=str(gap),U=str(net),K=str(gap-net)))
                st+=gap/k
                su+=net/k
        totals[s]=(st,su)
    D=sum(a for a,b in totals.values())/12
    U=sum(b for a,b in totals.values())/12
    assert D>0
    return U/D,totals,details


class Calendar:
    """Four target years, one common reference pool with each target left out."""
    def __init__(self,s,rows,strata,ratio,ref,real=False,h=H):
        self.cap=h
        # A cut at k is encoded by 2k. In real time 2k-1 means that the
        # projected day is k, the true threshold below it, and k may have
        # a tied control event. This encoding preserves weak ordering.
        self.real=real
        self.min_day=0 if real else 1
        self.s=s
        self.r=ratio
        x,c=cohort(s,rows,strata)
        d=lcm(10,*[len(t) for t in c.values()],
              *[len(v)*len(g) for g in x.values() for v in g],
              *[len(c[y])*len(x[y]) for y in TEST])
        self.d=d
        self.w=tuple(d//len(c[y]) for y in TEST)
        self.m=tuple(sum(1-e for t,e in c[y]) for y in TEST)
        self.outside=[d//len(v) for y,v in c.items() if y not in TEST for t,e in v if not e]
        self.grid=possible(self.outside+[w for w,n in zip(self.w,self.m) for _ in range(n)])
        self.residual={}
        self.before={}
        tied={t for y in TEST for t,e in c[y] if e}
        self.windows=[]
        self.cell=[]
        self.count=Counter()
        self.target=(ref[1]*ratio.denominator-ref[0]*ratio.numerator)*d
        assert self.target.denominator==1
        self.target=int(self.target)
        for i,y in enumerate(TEST):
            known=Counter()
            free=Counter()
            for year,times in c.items():
                if year!=y:
                    for t,e in times:
                        (known if e else free)[t]+=d//len(times)
            earliest=latest=None
            level=72*d//5
            lower=upper=0
            res={}
            for u in range(1,max(known)+1):
                lower+=known[u];upper+=known[u]+free[u]
                res[u]=level-lower
                if earliest is None and upper>=level:earliest=u
                if lower>=level:
                    latest=u
                    break
            assert earliest and latest
            dom=[2*u-v for u in range(earliest,latest+1)
                 for v in ((1,0)if real and u>earliest and u in tied else(0,))]
            self.residual[i]={q:res[q//2]for q in dom}
            self.before[i]={q:res[(q-1)//2]for q in dom}
            self.windows.append(dom)
            self.cell.append({q:LayerCell(x[y],c[y],(q+1)//2,d,h=h,left=bool(q%2)) for q in dom})
        self.count['raw']=prod(len(t) for t in self.windows)
        self.lower=[{t:obj.optimize(0,(self.min_day,)*obj.m,ratio)[0] for t,obj in cell.items()} for cell in self.cell]
        self.bad=[]

    def surviving(self,minimum):
        # Branch on the earliest possible score. The partial sums and
        # remaining minima need not be feasible together in order to prune.
        order=sorted(range(len(TEST)),key=lambda i:len(self.windows[i]),reverse=True)
        choices=[sorted((v,t) for t,v in minimum[i].items()) for i in order]
        init=sum(g[0][0] for g in choices)
        direct=[None]*len(order)
        def visit(depth,total):
            if depth==len(order):
                yield tuple(direct),total
                return
            i=order[depth]
            cand=choices[depth]
            for value,t in cand:
                cost=total+value-cand[0][0]
                if cost>=self.target:break
                good=True
                for j in order[:depth]:
                    u=direct[j]
                    if t<u and self.residual[i][t]>=self.before[j][u]+self.m[j]*self.w[j]:
                        good=False; break
                    if u<t and self.residual[j][u]>=self.before[i][t]+self.m[i]*self.w[i]:
                        good=False; break
                if good:
                    direct[i]=t
                    yield from visit(depth+1,cost)
        yield from visit(0,init)

    def screens(self,q,z):
        cuts=sorted(set(q))
        first={};before={}
        for t in cuts:
            m1=max(self.residual[i][t]+z[i]*self.w[i] for i,p in enumerate(q) if p==t)
            m2=min(self.before[i][t]+z[i]*self.w[i] for i,p in enumerate(q)if p==t)
            j=bisect_left(self.grid,m1)
            k=bisect_left(self.grid,m2)-1
            if j>=len(self.grid) or k<0:return
            first[t]=self.grid[j]
            before[t]=self.grid[k]
        for a,b in zip(cuts,cuts[1:]):first[b]=max(first[b],first[a])
        for a,b in reversed(list(zip(cuts,cuts[1:]))):before[a]=min(before[a],before[b])
        if any(first[a]>before[b] for a,b in zip(cuts,cuts[1:])):return
        base=[]
        for i,x in enumerate(q):
            f=[self.min_day]*(self.m[i]-z[i])
            for t in cuts:
                if t>x:
                    own=self.residual[i][x]+z[i]*self.w[i]
                    own=self.grid[bisect_left(self.grid,own)]
                    prior=max((first[u] for u in cuts if u<x),default=0)
                    at_x=max(own,prior) if self.real else first[x]
                    k=(before[t]-at_x)//self.w[i]
                    for j in range(k,len(f)):f[j]=min(self.cap,(t+1)//2-(x+1)//2)
            base.append(tuple(f))
        return cuts,first,before,base

    def verify(self,refine=False,zmin=(0,0,0,0)):
        assert len(zmin)==len(self.cell)
        minimum=[{t:o.optimize(zmin[i],(self.min_day,)*(o.m-zmin[i]),self.r)[0] for t,o in cell.items()}
                 if zmin[i] else self.lower[i] for i,cell in enumerate(self.cell)]
        for q,est in self.surviving(minimum):
            self.count['surviving']+=1
            gap=self.target-est
            ranges=[]
            for i,t in enumerate(q):
                prices=[]
                for z0 in range(zmin[i], self.m[i]+1):
                    price=self.cell[i][t].optimize(z0,(self.min_day,)*(self.m[i]-z0),self.r)[0]-minimum[i][t]
                    assert not prices or price>=prices[-1]
                    if price>=gap:
                        break
                    prices.append(price)
                ranges.append(prices)
            for increments in product(*(range(len(v)) for v in ranges)):
                if sum(v[k] for v,k in zip(ranges,increments))>=gap:continue
                z=tuple(j+k for j,k in zip(zmin,increments))
                self.count['zero_profiles']+=1
                t=self.screens(q,z)
                if not t:continue
                self.count['lattice']+=1
                best=[self.cell[i][q[i]].optimize(z[i],bounds,self.r) for i,bounds in enumerate(t[3])]
                score=sum(item[0] for item in best)
                if score>=self.target:continue
                self.count['remaining']+=1
                if not refine:
                    self.bad.append((score-self.target,q,z,best,t))
                else:
                    self.refine(q,z,t)
        return self.count


    def refine(self,q,z,cutdata):
        # e(t) = subset mass of all outside removals plus the z zero rows.
        # e is monotone. Retain only a lower bound on e at each cut.
        cuts,lower,limit,initial=cutdata
        grid=possible(self.outside+[w for w,n in zip(self.w,z) for _ in range(n)])
        grid_minus={i:possible(self.outside+[w for k,(w,n) in enumerate(zip(self.w,z))
                             if k!=i for _ in range(n)]) for i,x in enumerate(z) if x}
        cells=[self.cell[i][a] for i,a in enumerate(q)]
        best_seen=None
        def rec(j,prev_values,carry,spent):
            nonlocal best_seen
            t=cuts[j]
            # Even if all its zero rows have already occurred, a cohort
            # cannot count its own removals in its reference distribution.
            prior=sum(count*w for count,w,u in zip(z,self.w,q) if u<t)
            for i,v in grid_minus.items():
                if q[i]!=t:continue
                j0=bisect_left(v,max(prior,carry-z[i]*self.w[i]))
                if j0==len(v) or spent+v[j0]>=self.before[i][t]:return
            compulsory=sum(count*weight for count,weight,u in zip(z,self.w,q) if u<=t)
            last=j==len(cuts)-1
            next_t=None if last else cuts[j+1]
            room=sum(m*w for m,w in zip(self.m,self.w)) if last else limit[next_t]-spent-carry
            if room<0:return
            # Assign positive censored dates before next_t, in [t,next_t).
            # Whole days force at least one day of duration. A real
            # crossing may be projected to the same day as its cut.
            ranges=[]
            for i,p in enumerate(q):
                left=self.m[i]-z[i]-len(prev_values[i])
                eligible=last or p+2*self.min_day<next_t
                ranges.append((left,) if last else range(min(left,room//self.w[i])+1) if eligible else (0,))
            for inc in product(*ranges):
                self.count['branches']+=1
                cost=sum(k*w for k,w in zip(inc,self.w))
                if cost>room:continue
                fill=spent+sum(inc[i]*self.w[i] for i,u in enumerate(q) if u<t)
                need=lower[t]-fill
                if self.real:
                    # For thresholds that project together, the true order
                    # may unlock more positive rows within the same bin.
                    # Increasing requirements first minimize the needed mass.
                    tied=[i for i,u in enumerate(q) if u==t]
                    req={i:self.residual[i][t]+z[i]*self.w[i] for i in tied}
                    need=lower[t]-spent-cost
                    for i in sorted(tied,key=req.get):
                        need=max(need,req[i]-fill)
                        fill+=inc[i]*self.w[i]
                j0=bisect_left(grid,max(carry,compulsory,need))
                if j0>=len(grid): continue
                e=grid[j0]
                if not last and spent+cost+e>limit[next_t]:continue
                blocks=[v+(min(self.cap,max((t+1)//2-(q[i]+1)//2,self.min_day)),)*inc[i] for i,v in enumerate(prev_values)]
                bounds=[]
                for i,v in enumerate(blocks):
                    if last:
                        b=v
                    else:
                        rest=min(self.cap,max((next_t+1)//2-(q[i]+1)//2,self.min_day))
                        b=v+(rest,)*(self.m[i]-z[i]-len(v))
                    bounds.append(tuple(max(c,d) for c,d in zip(b,initial[i],strict=True)))
                scores=[cells[i].optimize(z[i],b,self.r) for i,b in enumerate(bounds)]
                total=sum(u[0] for u in scores)
                if total>=self.target:
                    continue
                if last:
                    if best_seen is None or total<best_seen[0]:
                        best_seen=(total,q,z,scores,bounds)
                else:
                    rec(j+1,blocks,e,spent+cost)
        rec(0,[() for _ in q],0,0)
        if best_seen is not None:
            self.bad.append((best_seen[0]-self.target,*best_seen[1:]))
        else:
            self.count["resolved"]+=1

