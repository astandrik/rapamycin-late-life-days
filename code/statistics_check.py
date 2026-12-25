"""Model-based sensitivity. No design-based significance is claimed."""
from math import fsum,exp,sqrt,log,log1p
from inputs import data,ROOT,F,mean,W,H,ARMS,write
from late_days import cells
from external import sample
BLOCKS=(1,2,3,4,5,6,8,12)

def primary():
    g=data()
    q13={(a['site'],a['year']):a['q']for a in cells(mode='ref13')}
    terms=[];dif=[]
    for row in cells():
        s,y=row['site'],row['year']
        q=q13[s,y]
        dif.append(abs(row['q']-q))
        for arm in (*ARMS[y],'Control'):
            vals=g[s,y,arm]
            sign=1 if arm!='Control' else -1
            w=F(sign,12*len(vals)*(len(ARMS[y]) if sign>0 else 1))
            for t,e in vals:
                value=H if not e and sign<0 else W(t,q)
                terms.append((w,F(value,H)))
    assert len(terms)==1960 and mean(dif)==F(7,3)
    return terms,mean(dif)

def transported():
    g=sample()
    cut=[t['q'] for t in cells()]
    def score(t):return F(sum(W(t,q)for q in cut),len(cut)*H)
    return [(F(sgn,len(g['f',a])),score(t))for sgn,a in [(1,'R'),(-1,'C')]for t in g['f',a]]
def product_terms(terms,grid):
    assert sum(v for v,x in terms if v>0)==1 and sum(v for v,x in terms if v<0)==-1
    coefs=set(w for w,x in terms)
    assert all(0<=x<=1 for w,x in terms)
    ret=[]
    for a,c in grid:
        assert all(1+a*w*(u-c)>=0 for w in coefs for u in (0,1))
        ret.append((a,fsum(log1p(float(a*w*(x-c)))for w,x in terms)))
    return ret

def bound(terms,grid,name,offset):
    score=H*sum(w*x for w,x in terms)
    proxy=sum(w*w for w,x in terms)
    ret=[]
    logterms=product_terms(terms,grid)
    for m in BLOCKS:
        def value(days):
            return fsum(exp((l-a*days/H)/m)for a,l in logterms)/len(logterms)
        for level in (20,60,120):
            l,u=-H,H
            if len(logterms)==1:
                l=min(-H,(logterms[0][1]-m*log(level))*H/logterms[0][0]-1)
            for _ in range(68):
                mid=(l+u)/2
                if value(mid)>level:l=mid
                else:u=mid
            assert abs(value(l)-level)<1.e-8
            hff=float(score)-H*sqrt(float(m*proxy)*log(level)/2)
            for key,shift in [('trained',0),('translated',float(offset))] if offset else [('fixed',0)]:
                ret.append(dict(series=name,estimand=key,block=m,inverse_level=level,
                        adverse_days='%.9f'%score,shift='%.9f'%shift,
                        product_at_zero='%.11g'%value(shift),lower='%.9f'%(l-shift),
                        hoeffding='%.9f'%(hff-shift)))
    return ret
def run():
    terms,loss=primary()
    grid=[(a,c) for a in range(160,961,160) for c in (F(),F(1,8),F(1,4),F(1,2))]
    out=bound(terms,grid,'ITP',loss)
    # A single exploratory endpoint bet. It can vanish for unobserved
    # configurations, but the observed controls all score zero.
    out+=bound(transported(),[(52,0)],'C3',0)
    write(ROOT/'results'/'blocks.csv',out)
    for v in out:
        if v['inverse_level']==20 and v['estimand']!='trained' and v['block'] in (1,4,5,6):
            print(v['series'],v['block'],v['adverse_days'],v['lower'],v['hoeffding'])
if __name__=='__main__':run()
