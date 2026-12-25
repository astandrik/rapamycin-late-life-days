"""Post hoc sensitivity. Change eligibility for scoring but keep reference ages.
Each gate may vary independently by site and index year. These are observed
records beyond the gate, not all animals that could have survived to it.
"""
from inputs import ROOT,write,SITES,TEST,F,H,data
from late_days import by_cell,band
from levels import LayerCell
from calendar_bound import Calendar,possible as subset_weights
from bisect import bisect_left
from math import lcm,prod

def graph_min(a,costs,discrete=False):
    # Independent implementation of the pair test, bit sets for the last two ages.
    order=sorted(range(4),key=lambda i:len(costs[i]))
    opt=[sorted((p,t) for t,p in costs[i].items()) for i in order]
    if discrete:
        other={(i,j):subset_weights(a.outside+
               [w for k,(w,m) in enumerate(zip(a.w,a.m))if k not in (i,j)for _ in range(m)])
               for i in range(4) for j in range(4)if i!=j}
    def possible(i,k,j,l):
        t,u=opt[i][k][1],opt[j][l][1]
        if t==u:return True
        ia,ib=(order[i],order[j]) if t<u else (order[j],order[i])
        # At most that cohort's removed rows can be added back to the strict cut.
        low=a.residual[ia][min(t,u)]-a.w[ib]*a.m[ib]
        high=a.before[ib][max(t,u)]
        if not discrete:return low<high
        grid=other[ia,ib]
        k0=bisect_left(grid,low)
        return k0<len(grid) and grid[k0]<high
    mask={(i,k,j):sum(1<<l for l in range(len(opt[j])) if possible(i,k,j,l))
          for i in range(3) for k in range(len(opt[i])) for j in range(i+1,4)}
    best=None
    for i,(c,_) in enumerate(opt[0]):
        for j,(d,_) in enumerate(opt[1]):
            if not mask[0,i,1]>>j&1:continue
            same=mask[0,i,3]&mask[1,j,3]
            rest=mask[0,i,2]&mask[1,j,2]
            while rest:
                k=(rest&-rest).bit_length()-1
                rest&=rest-1
                last=same&mask[2,k,3]
                if last:
                    l=(last&-last).bit_length()-1
                    v=c+d+opt[2][k][0]+opt[3][l][0]
                    if best is None or v<best:best=v
    assert best is not None
    return best

def profiles(a,flexible):
    pay=[];days=[];sizes=[];nX=nY=mX=mY=0
    for i,y in enumerate(TEST):
        xs,c=by_cell(a.s,y)
        nominal=600 if y in (2005,2015)else 270
        cutoffs=({nominal-30}|{t for t,e in c+sum(xs,[]) if abs(t-nominal)<=30}
                 if flexible else {nominal})
        scores={}
        mean_bounds=[]
        sizes.append(len(cutoffs))
        for cut in sorted(cutoffs):
            def retained(d):return [(t,e)for t,e in d if t>cut]
            xg=list(map(retained,xs));b=retained(c)
            if not flexible:
                nX+=sum(map(len,xg));nY+=len(b)
                mX+=sum(1-e for t,e in sum(xg,[]));mY+=sum(1-e for t,e in b)
            unit=lcm(*map(len,xg))
            # Equal dose weights among retained records. Splitting a removed
            # row into clones with separate completions relaxes the minimum.
            x=sum((arm*(unit//len(arm))for arm in xg),[])
            m=sum(1-e for t,e in b)
            for code in a.windows[i]:
                q=(code+1)//2
                cell=LayerCell([x],b,q,lcm(len(x),len(b)),left=bool(code%2))
                p=F(cell.optimize(0,(a.min_day,)*m,F(1,2))[0],cell.d)
                scores[code]=min(scores.get(code,p),p)
                mean_bounds.append(band(x,b,q,H))
        pay.append(scores)
        days.append((min(p for p,q in mean_bounds),max(q for p,q in mean_bounds)))
    den=lcm(*(v.denominator for d in pay for v in d.values()))
    costs=[{t:int(val*den) for t,val in m.items()} for m in pay]
    best=graph_min(a,costs)
    a.target=best+1
    assert min(v for q,v in a.surviving(costs))==best
    strong=graph_min(a,costs,True)
    assert strong>=best
    return (F(best,den),sum(x for x,y in days),sum(y for x,y in days),
            prod(sizes),nX,nY,mX,mY,F(strong,den))
def run():
    table=[];g=data()
    for real in (False,True):
        for flex in (False,True):
            results=[profiles(Calendar(s,g,False,F(1,2),(0,0),real),flex)for s in SITES]
            score,low,high=[sum(v)/12 for v in list(zip(*results))[:3]]
            assert score>0 and low>0
            count=prod(r[3]for r in results)
            row=dict(times='real' if real else 'whole',gates='variable' if flex else 'nominal',
                     sets=count,lower_2U_D=score,days='%.9f'%score,D_low='%.9f'%low,
                     D_high='%.9f'%high,ratio_lower='%.9f'%(F(1,2)+score/(2*high)))
            for j,name in enumerate(('active','controls','active_missing','control_missing'),4):
                row[name]=sum(r[j]for r in results) if not flex else ''
            row['other_year_grid']=sum(r[-1]for r in results)/12
            row['grid_days']='%.9f'%row['other_year_grid']
            table.append(row)
            print(row['times'],row['gates'],count,float(score))
    write(ROOT/'results'/'landmark.csv',table)
if __name__=='__main__':run()
