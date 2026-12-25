"""C3B6F1 contrasts with training and scoring controls separated by rank."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb
from inputs import ROOT,load,mean,W,write
from late_days import cells
from levels import envelope

def sample():
    g=defaultdict(list)
    for v in load(ROOT/'inputs/c3.csv'):
        assert v['event']=='1'
        g[v['sex'],v['arm']].append(int(v['day']))
    return {k:sorted(v) for k,v in g.items()}
def compact(v):
    return {k:('%.10f'%t if isinstance(t,F)else t)for k,t in v.items()}
def split(x,y,h=150):
    assert len(y)==52
    num=comb(52,26)
    tbl=[]
    for a,b,c in combinations(range(23,52),3):
        q=y[a]
        # 23 earlier indices and index a are in training. Of the a earlier
        # indices the a-23 validation values make zero contribution.
        test=[0]*(a-23)+[W(t,q,h)for i,t in enumerate(y) if i>a and i not in (b,c)]
        treated=[W(t,q,h)for t in x]
        assert len(test)==26
        D,U=envelope(treated,test,h)
        assert D==mean(treated)-mean(test)
        tbl.append((a+1,b+1,c+1,q,comb(a,23),D,U))
    assert len(tbl)==3654 and sum(v[4]for v in tbl)==num
    return tbl

def run():
    g=sample()
    overall=[];curve=[]
    qlist=[a['q'] for a in cells()]
    for sex in ['f','m']:
        y=g[sex,'C']
        for arm in ['R','A']:
            x=g[sex,arm]
            q=y[46]
            xs=[W(t,q)for t in x]
            ys=[W(t,q)for t in y]
            D,U=envelope(xs,ys)
            a=split(x,y)
            n=comb(52,26)
            grid=sorted(set(r[3]for r in a))
            for t in grid:
                opts=[r for r in a if r[3]==t]
                d=mean(W(u,t)for u in g[sex,'R'])-mean(W(u,t)for u in g[sex,'A'])
                curve.append(compact(dict(sex=sex,arm=arm,q=t,classes=len(opts),
                    splits=sum(v[4] for v in opts),low=min(v[5]for v in opts),
                    high=max(v[5] for v in opts),net_low=min(v[6]for v in opts),R_minus_A=d)))
            tr=mean(mean(W(t,q) for q in qlist) for t in x)
            co=mean(mean(W(t,q) for q in qlist) for t in y)
            fav=sum(r[4] for r in a if r[5]>0 and 2*r[6]>r[5])
            ave=sum(r[4]*r[5]for r in a)/n
            lo=min(r[5]for r in a); hi=max(r[5]for r in a)
            overall.append(compact(dict(sex=sex,arm=arm,Nx=len(x),Ny=len(y),
                same_q=q,reach_x=sum(t>q for t in x),reach_y=sum(t>q for t in y),
                same_D=D,same_U=U,same_ratio=U/D,ITP_D=tr-co,ITP_control=co,
                ITP_exact=str(tr-co),min_q=min(grid),max_q=max(grid),unique_q=len(grid),
                split_min=lo,split_max=hi,split_avg=ave,exact_min=str(lo),exact_max=str(hi),
                exact_avg=str(ave),min_U=min(r[6]for r in a),
                forced_half=fav,total=n,fraction=F(fav,n),
                nonpositive=sum(r[4] for r in a if r[5]<=0))))
            print(sex,arm,'fixed',q,'ITP',float(tr-co),'split',float(lo),float(hi),float(ave),
                  'forced-half',float(F(fav,n)))
    alt=[]
    for h in (120,150):
        v=split(g['f','R'],g['f','C'],h)
        lo=min(z[5]for z in v)
        n=sum(z[4]for z in v if z[5]<=0)
        first=next(t for t in v if t[:3]==(24,25,26))
        assert first[5]==lo
        alt.append(dict(cap=h,threshold=first[3],min_D=lo,nonpositive=n,
                        total=sum(z[4] for z in v)))
    write(ROOT/'results'/'external_caps.csv',alt)
    write(ROOT/'results'/'external.csv',overall)
    write(ROOT/'results'/'external_by_age.csv',curve)
if __name__=='__main__':run()
