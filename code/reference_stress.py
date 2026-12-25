"""Add one arbitrary reference cohort, retaining 1/17 weight per reference year.
The new cohort has at least p of its events by day 1100 at every site.
"""
from collections import Counter
from itertools import accumulate
from late_days import groups,by_cell,age,band
from inputs import TEST,YEARS,SITES,H,mean,ROOT,F,write
A=1100
def run():
    keys={F(0),F(1)};hist={}
    historical=min(F(sum(e for t,e in g if t<=A),len(g)) for (s,y,n),g in groups.items() if n=='Control')
    for s in SITES:
        for y in TEST:
            ref=tuple(v for v in YEARS if v!=y)
            x,b=by_cell(s,y);x=sum(x,[])
            lo=age(s,ref,'early',F(1430,16))
            counts=Counter()
            for j in ref:
                c=groups[s,j,'Control']
                for t,e in c:
                    if e:counts[t]+=F(1,len(c))
            assert 1700>max(counts) and 1700>max(t for t,e in x+b)
            counts[A]+=0  # include the new CDF anchor even without a recorded event
            rem=F(153,10)
            days=[]
            for t in sorted(counts):
                rem-=counts[t]
                if A<=t and 0<rem<1:keys.add(rem)
                if rem<=1:days.append((rem,t))
                if rem<=0:break
            # After the largest recorded day the per-cell lower envelope
            # is constant. 1700 represents all arbitrarily late cuts.
            vals=[band(x,b,u,H)[0] for u in range(lo,1701)]
            hist[s,y]=(days,vals,lo,list(accumulate(vals,min)))
    def test(p):
        best=[];act=[];qs=[]
        for (s,y),(days,v,lo,lows) in hist.items():
            # Latest possible cut with the single extra CDF >= p at A.
            # The two-point witness has masses p at A and 1-p at day 1700.
            # Impute all control removals at 2000 and active removals at last.
            k=min(next((t for a,t in days if a<=0),1700),
                  max(A,next((t for a,t in days if a<=p),1700)))
            best.append(lows[k-lo]);act.append(v[k-lo]);qs.append(k)
        return mean(best),mean(act),qs
    steps=sorted(keys)
    j=next(i for i,p in enumerate(steps) if test(p)[0]>0)
    assert j>0 and test(steps[j-1])[1]<0
    print('Threshold',steps[j],float(steps[j]),'min historical fraction',historical)
    out=[]
    for name,p in [('unrestricted',F()),('previous',steps[j-1]),('critical',steps[j]),
                   ('quarter',F(1,4)),('half',F(1,2)),('historical',historical)]:
        lo,realized,qs=test(p)
        out.append(dict(fraction=name,p=p,bound=lo,attained_value=realized,
                        lower_days='%.9f'%lo,example_days='%.9f'%realized,
                        cutoffs=' '.join(map(str,qs))))
        print(name,float(lo),float(realized))
    write(ROOT/'results'/'reference_stress.csv',out)
if __name__=='__main__':run()
