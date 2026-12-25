"""Independent exclusion pass on the primary 150-day table.

Compares every cut root in a compatibility graph and all competitive
zero-count profiles using different cell costs. Does not import the original
calendar code or its layer formula. The proposed target fractions, taken from
the accompanying tables, have to pass integer sublevel tests here as well.
The script is not a formal proof of the enumerator.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import combinations,product
from math import lcm,prod,ceil
from functools import lru_cache
from pathlib import Path
from bisect import bisect_left
import csv
ROOT=Path(__file__).resolve().parents[1]
def read(s):
    with (ROOT/s).open()as f:return list(csv.DictReader(f))
TEST=(2005,2006,2009,2015)
def totals(w):
    r={0}
    for x,n in Counter(w).items():r={z+u*x for u in range(n+1)for z in r}
    return sorted(r)
def small_ge(values,z):
    j=bisect_left(values,z)
    return values[j] if j<len(values)else float('inf')
def last_below(values,z):
    j=bisect_left(values,z)
    return values[j-1] if j else -1
def setup(s,split):
    y=defaultdict(list);x=defaultdict(lambda:defaultdict(list))
    for row in read('inputs/itp.csv'):
        if row['site']!=s:continue
        t,e=int(row['days']),int(row['event']);j=int(row['year'])
        if row['arm']=='Control':y[j].append((t,e))
        else:x[j][row['arm'] if split else 'pooled'].append((t,e))
    return y,[list(x[j].values()) for j in TEST]
def merge_floor(fixed,sel,Ymass):
    # Scaled upper capacity of the combined marginal. Ignore the Y quota.
    o=list(fixed)
    for v,c in Counter(sel).items():o.append((v,c*Ymass))
    return sorted(o,reverse=True)

class AlternativeCalendar:
    def __init__(self,s,real,split,mode,h=150):
        self.s,self.real,self.split,self.h=s,real,split,h
        if mode not in ('omit','ratio','strict','count') or h!=150:
            raise ValueError('Only the specified 150-day tests are defined here')
        self.y,self.x=setup(s,split)
        self.years=TEST
        if mode=='omit':
            assert not split and not real
            del self.y[2009]
            self.x=[arm for y,arm in zip(TEST,self.x)if y!=2009]
            self.years=tuple(y for y in TEST if y!=2009)
        self.ids=tuple(range(len(self.years)))

        self.d=lcm(10,*[len(v)for v in self.y.values()],
                   *[len(self.y[y])*len(self.x[i])for i,y in enumerate(self.years)],
                   *[len(a)*len(v)for v in self.x for a in v])
        self.w=[self.d//len(self.y[y]) for y in self.years]
        self.mx=[sum(1-b for t,b in self.y[y])for y in self.years]
        self.external=[self.d//len(v) for y,v in self.y.items() if y not in self.years for t,b in v if not b]
        self.grid=totals(self.external+sum(([u]*m for u,m in zip(self.w,self.mx)),[]))
        self.sites=Counter()
        self.bad=None
        self.minpos=0 if real else 1
        if mode=='omit':
            self.r=F(1,2)
            bound={'TJL':F(-1131,100),'UM':F(341,10),'UT':F(-2184,100)}[s]
            self.threshold=ceil(self.d*bound)
            self.extra=[0]*(sum(self.mx)+1)
        elif mode in ['ratio','strict']:
            status='stratified' if split else 'pooled'
            name='real' if real else status
            row,=[v for v in read('results/'+name+'_proof.csv')if v['site']==s and v['design']==status]
            self.r=F(row['infimum'if real else 'ratio'])
            numerator=F(row['margin'])*self.d*self.r.denominator
            assert numerator.denominator==1
            self.threshold=int(numerator)+(mode=='strict')
            self.extra=[0]*(sum(self.mx)+1)
        else:
            self.r=F(1,2)
            status='stratified' if split else 'pooled'
            rows=[v for v in read('results/'+('real_'if real else '')+'count_proof.csv')if v['site']==s and v['design']==status]
            required=([0,7 if real else 6] if s=='TJL' else [0]) if split else list(
                range(min(sum(self.mx),8 if real else 7)+1))
            assert sorted(int(t['at_least_early']) for t in rows)==required
            targets=[ceil(self.d*max(F(r['site_bound'])for r in rows if int(r['at_least_early'])<=k))for k in range(sum(self.mx)+1)]
            self.threshold=targets[0];self.extra=[x-self.threshold for x in targets]
        self.q=[];self.early={};self.late={};self.xbase={};self.ybase={}
        for i,y in enumerate(self.years):
            obs=Counter();option=Counter()
            for a,g in self.y.items():
                if a!=y:
                    for t,e in g:
                        if e:obs[t]+=self.d//len(g)
                        option[t]+=self.d//len(g)
            level=9*(len(self.y)-1)*self.d//10
            def first(x):return next(t for t in sorted(x)if sum(v for k,v in x.items()if k<=t)>=level)
            lo,hi=first(option),first(obs)
            assert all(t<lo for arr in self.x[i]+[self.y[y]]for t,e in arr if not e)
            qs=[]
            for k in range(lo,hi+1):
                mark=real and mode!='strict'and k>lo and any((k,1)in self.y[o]for o in self.years)
                for left in range(1+mark):
                    j=2*k-left
                    self.early[i,j]=level-sum(w for t,w in obs.items()if t<k)
                    self.late[i,j]=self.early[i,j]-(0 if left else obs[k])
                    qs.append(j)
                    self.ybase[i,j]=tuple(min(h,t-k)for t,e in self.y[y]if e and t>=k+1-left)
                    self.xbase[i,j]=[]
                    for g in self.x[i]:
                        fixed=tuple(min(h,t-k)for t,e in g if e and t>=k+1-left)
                        self.xbase[i,j].append((fixed,sum(1-e for t,e in g),self.d//len(g)))
            self.q.append(qs)
        assert max(max(v) for v in self.q)-min(min(v) for v in self.q)<=2*h
        self.prices=[{q:self.cost(i,q,(self.minpos,)*self.mx[i])for q in vals}for i,vals in enumerate(self.q)]
        self.steps=[(self.r.denominator-self.r.numerator)*h*w for w in self.w]
        # In the relaxed greedy selection, a newly entering control at
        # the cap increases the selected mass by its own weight and can
        # itself be selected. Thus an earlier non-entrant costs at least
        # (denominator - numerator) times cap times this row weight.
        self.vectors=[]
        for v in product(*(range(n+1)for n in self.mx)):
            self.vectors.append((self.extra[sum(v)]-sum(a*b for a,b in zip(self.steps,v)),v))
        self.vectors.sort(reverse=True)
        self.slack=self.vectors[0][0]
        self.sites['roots']=prod(map(len,self.q))
        self.sites['vectors_per_root']=len(self.vectors)
        self.limits={}
        for i in self.ids:
            for q in self.q[i]:
                self.limits[i,q]=[(small_ge(self.grid,self.late[i,q]+k*self.w[i]),
                    last_below(self.grid,self.early[i,q]+k*self.w[i])) for k in range(self.mx[i]+1)]
    @lru_cache(maxsize=4096)
    def cost(self,i,q,floors):
        # Integer K high-active rows at fixed selection of high controls.
        # Ignore mandatory positive-positive overlap, hence a safe lower bound.
        a,b=self.r.numerator,self.r.denominator
        g=b-a
        h=self.h
        uy=self.w[i]
        Y=self.ybase[i,q]
        yc=sum(Y)*uy
        best=None
        arms=self.xbase[i,q]
        for ell in range(len(floors)+1):
            highY=(len(floors)-ell)*uy
            top=(len(Y)+ell)*uy
            active=0
            for X,m,ux in arms:
                fixed=[(v,ux)for v in X]+[(v,uy)for v in Y]
                values=merge_floor(fixed,floors[:ell],uy)
                j=base=upto=0
                vmax=0
                profit=None
                for k in range(m,-1,-1):
                    amount=top-k*ux
                    while amount>upto:
                        v,w=values[j];j+=1
                        base+=v*w;upto+=w;vmax=v
                    picked=(base-(upto-amount)*vmax+k*ux*h)if amount>0 else top*h
                    v=g*k*ux*h-b*picked
                    profit=v if profit is None else min(profit,v)
                active+=g*sum(X)*ux+profit
            assert active%len(arms)==0
            total=active//len(arms)+a*(yc+sum(floors[:ell])*uy)-g*highY*h
            best=total if best is None else min(total,best)
        return best

    def roots(self):
        # Contract incompatibilities before enumerating the product.
        links={}
        for i,j in combinations(self.ids,2):
            grain=totals(self.external+sum(([self.w[k]]*self.mx[k]for k in self.ids if k not in (i,j)),[]))
            def valid(q,v):
                if q==v:return True
                u,w=(i,j)if q<v else (j,i)
                return small_ge(grain,self.late[u,min(q,v)]-self.mx[w]*self.w[w])<self.early[w,max(q,v)]
            for k in self.q[i]:links[i,k,j]={v for v in self.q[j]if valid(k,v)}
        sizes=[prod(len(a)for a in self.q[i+1:]) for i in self.ids]
        prices=self.prices
        best=[min(v.values())for v in prices]
        init=sum(best)
        def extend(prefix,surplus):
            i=len(prefix)
            if i==len(self.ids):
                self.sites['q']+=1
                yield prefix,surplus
                return
            options=set(self.q[i])
            for j,t in enumerate(prefix):options&=links[j,t,i]
            self.sites['pair_out']+=(len(self.q[i])-len(options))*sizes[i]
            for q in sorted(options):
                cost=surplus+prices[i][q]-best[i]
                if cost<self.slack:yield from extend(prefix+(q,),cost)
                else:self.sites['cost_out']+=sizes[i]
        yield from extend((),init-self.threshold)

    def review(self):

        for q,surplus in self.roots():
            bands=[self.limits[i,q[i]]for i in self.ids]
            for which,(stop,z) in enumerate(self.vectors):
                if stop<=surplus:
                    self.sites['vector_out']+=len(self.vectors)-which
                    break
                self.sites['z']+=1
                target=self.threshold+self.extra[sum(z)]
                L,U=zip(*(bands[i][z[i]]for i in self.ids))
                if max(L)>self.grid[-1] or min(U)<0:continue
                if any(L[i]>U[j]for i in self.ids for j in self.ids if q[i]<q[j]):continue
                self.sites['mass']+=1
                floors=[]
                for i in self.ids:
                    arr=[]
                    for j in self.ids:
                        if q[j]>q[i]:
                            threshold=(U[j]-L[i])//self.w[i]
                            d=(q[j]+1)//2-(q[i]+1)//2
                            arr.append((threshold,min(d,self.h)))
                    n=self.mx[i]-z[i]
                    f=[self.minpos]*n
                    for k,d in sorted(arr,key=lambda t:t[1]):
                        if k<n:f[k:]=[d]*(n-k)
                    floors.append(tuple(f))
                r=sum(self.cost(i,q[i],b)for i,b in enumerate(floors))
                if r>=target:continue
                self.sites['rest']+=1
                self.tighten(q,z,L,U,floors,target)
        s=self.sites
        assert s['roots']==s['pair_out']+s['cost_out']+s['q']
        assert s['q']*s['vectors_per_root']==s['vector_out']+s['z']
        return s

    def tighten(self,q,z,L,U,floors,target):
        # Consider each ordered partition of a tied code into true cut times.
        def groups(indices):
            if not self.real:
                yield (indices,)
                return
            for n in range(1,len(indices)+1):
                for r in product(range(n),repeat=len(indices)):
                    if len(set(r))==n:
                        yield tuple(tuple(u for u,j in zip(indices,r)if j==i)for i in range(n))
        slices=sorted(set(q))
        choices=[list(groups(tuple(i for i in self.ids if q[i]==t))) for t in slices]
        neutral=self.external+sum(([w]*k for w,k in zip(self.w,z)),[])
        aux=totals(neutral)
        excluding={}
        for i in self.ids:
            if z[i]:
                sub=list(neutral)
                for _ in range(z[i]):sub.remove(self.w[i])
                excluding[i]=totals(sub)
            else:excluding[i]=aux
        def date(i):return (q[i]+1)//2
        for sorting in product(*choices):
            batches=sum(sorting,())
            indices=[next(k for k,w in enumerate(batches)if i in w)for i in self.ids]
            self.sites['orders']+=1
            def walk(k,arr,prev):
                group=batches[k]
                prevP=sum(self.w[i]*len(arr[i])for i in self.ids)
                prevZ=sum(self.w[i]*z[i]for i in self.ids if indices[i]<k)
                # Mass outside a cohort's own zeros, strictly before this time.
                for i in group:
                    must=small_ge(excluding[i],max(prevZ,prev-self.w[i]*z[i]))
                    if must+prevP>=self.early[i,q[i]]:return
                last=k==len(batches)-1
                low=max(L[i]for i in group)
                ceiling=min((U[i]for i in self.ids if indices[i]>k),default=self.grid[-1])
                comp=prevZ+sum(self.w[i]*z[i]for i in group)
                room=ceiling-prevP-max(comp,prev)
                if room<0:return
                lower=[min(self.h,max(self.minpos,date(group[0])-date(i)))for i in self.ids]
                spans=[]
                for i in self.ids:
                    left=len(floors[i])-len(arr[i])
                    if last:spans.append((left,));continue
                    ok=indices[i]<=k and (self.real or date(i)+1<date(batches[k+1][0]))
                    spans.append(range(min(left,room//self.w[i])+1) if ok else (0,))
                for counts in product(*spans):
                    self.sites['edges']+=1
                    total=prevP+sum(n*w for n,w in zip(counts,self.w))
                    # Only rows from strictly earlier thresholds can already
                    # enter at this cut. Later choices are optimistic here.
                    force=low-total+sum(counts[i]*self.w[i]for i in group)
                    e=small_ge(aux,max(prev,comp,force))
                    if e+total>ceiling:continue
                    nextarr=[arr[i]+(lower[i],)*counts[i]for i in self.ids]
                    def complete(i):
                        values=nextarr[i]
                        if len(values)<len(floors[i]):
                            nxt=min(self.h,max(self.minpos,date(batches[k+1][0])-date(i)))
                            values+= (nxt,)*(len(floors[i])-len(values))
                        return tuple(map(max,values,floors[i]))
                    bounds=[complete(i)for i in self.ids]
                    value=sum(self.cost(i,q[i],bounds[i])for i in self.ids)
                    if value>=target:continue
                    if last:
                        self.sites['miss']+=1
                        if not self.bad or value-target<self.bad[0]:
                            self.bad=(value-target,q,z,batches,bounds)
                    else:walk(k+1,nextarr,e)
            walk(0,[() for i in self.ids],0)



def run():
    columns=('roots','pair_out','cost_out','q','vectors_per_root','vector_out','z',
             'mass','rest','orders','edges','miss')
    rows=[]
    for mode,split,real,s in product(('ratio','strict','count'),(False,True),(False,True),('UM','UT','TJL')):
        if mode=='strict' and (not real or s!='UM'):continue
        p=AlternativeCalendar(s,real,split,mode)
        counts=p.review()
        assert p.bad is None and not counts['miss'],(mode,s,real,split,p.bad)
        rows.append(dict(mode=mode,site=s,design='stratified'if split else 'pooled',
                     grid='real'if real else 'whole',**{k:counts[k] for k in columns}))
        if mode=='ratio':
            # The target raised by one grid unit must not be certified.
            p.threshold+=1
            p.sites=Counter(roots=counts['roots'],vectors_per_root=len(p.vectors))
            p.review()
            assert p.bad is not None and p.bad[0]==-1
        p.cost.cache_clear()
    with (ROOT/'results'/'independent.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print('PASS separate calendar check',len(rows),'site targets and 12 rejected increases')
    print('Root visits',sum(r['roots']for r in rows),'cost-screened profiles',sum(r['z']for r in rows))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run()
