"""A uniform upper bound on D_g/g(150) from empirical survival differences."""
from inputs import ROOT,H,ARMS,F,data,load,write,mean
from math import lcm
def run():
    g=data();out=[]
    for v in load(ROOT/'results/cells.csv'):
        s,y,lo,hi=v['site'],int(v['year']),int(v['qlo']),int(v['qhi'])
        x=sum([g[s,y,k] for k in ARMS[y]],[]);b=g[s,y,'Control']
        def level(t):
            return (F(sum(not e or a>t for a,e in x),len(x))-
                    F(sum(e and a>t for a,e in b),len(b)))
        # An event contributes to a positive duration layer z iff its
        # integer day exceeds ceil(q+z)-1. Missing x can all cross, y need not.
        qstar=max(range(lo,hi+H),key=level)
        val=level(qstar)
        # Different implementation from a running sum of net mass changes.
        d=lcm(len(x),len(b))
        change={t:0 for t in range(lo+1,hi+H)}
        for obs,sign in [(x,-1),(b,1)]:
            for t,e in obs:
                if t in change and e:change[t]+=sign*d//len(obs)
        path=[level(lo)]
        for z in change.values():path.append(path[-1]+F(z,d))
        assert max(path)==val
        out.append(dict(site=s,year=y,first=lo,last=hi+H-1,maximum=val,at=qstar))
    upper=mean(v['maximum']for v in out)
    assert upper==F(4220807,11366784)
    ratios=[F(r[k])for file,k in [('pooled_proof','ratio'),('stratified_proof','ratio'),
        ('real_proof','infimum')]for r in load(ROOT/'results'/(file+'.csv'))]
    c=F(84691,1033344);e=F(49551389,3788928)
    best=min((c+(1-2*r)*e)/(48*upper)for r in ratios)
    assert best>F(31,1000)
    lo=F(load(ROOT/'results/sensitivity.csv')[0]['exact_low'])
    slope=e/24-lo/30
    assert slope==F(360401,4561920)
    print('D/g(150) maximum envelope',upper,'coefficient',best,'mean gain increment',slope)
    write(ROOT/'results/value_bound.csv',out)
if __name__=='__main__':run()
