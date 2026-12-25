"""Secondary measurement test. Never changes a source record or spreadsheet."""
from inputs import ROOT,TEST,F,H,W,load,write,data,mean
from calendar_bound import witness
from late_days import cells,by_cell

def example_plan():
    plan=load(ROOT/'inputs/global_break.csv')
    specials={2006:[1142]*3+[1143]+[1154]*14,2009:[1135]+[1142]*8}
    for a in plan:
        y=int(a['year'])
        if a['site']=='TJL' and y in specials:
            j=int(a['removed'])-1
            a['imputed']=str(specials[y][j] if j<len(specials[y])else 1400)
    return plan

def modified(y):
    g=data()
    if y:
        rows=g['UT',y,'Control']
        assert y in (2011,2017)and rows.count((1094,1))==1
        rows[rows.index((1094,1))]=(1095,1)
    return g

def run():
    plan=example_plan()
    out=[]
    for change in (0,2011,2017):
        r,t,examples=witness(modified(change),False,plan)
        D,U=[sum(a)/12 for a in zip(*t.values())]
        ages={(a['site'],a['year']):a['q'] for a in examples}
        entered=sum(int(a['imputed'])>ages[a['site'],int(a['year'])]
                    for a in plan if int(a['year']) in TEST)
        assert entered==79 and (r>F(1,2) if not change else r<F(1,2))
        out.append(dict(UT_reference_change=change or 'none',UT_2005_q=ages['UT',2005],
                    entrants=entered,D=D,U=U,ratio=r,percent='%.8f'%(100*r)))
    write(ROOT/'results'/'one_day.csv',out)
    print('Single-integer perturbations',[(r['UT_2005_q'],r['percent'])for r in out])
    # Allow all fixed event days to move by up to a day. Leave removals
    # and membership fixed. The entire range of q broadens by at most one.
    rows=[]
    for a in cells():
        s,y=a['site'],a['year']
        x,c=by_cell(s,y)
        vals=[mean(W(t-e,q) for t,e in sum(x,[]))-
              mean(W(t+1,q) if e else H for t,e in c)
              for q in range(a['qlo']-1,a['qhi']+2)]
        assert min(vals)==vals[-1]
        rows.append(vals[-1])
    # All known active events earliest, all known controls latest.
    g=data()
    for k,v in g.items():
        sign=1 if k[-1]=='Control'else -1
        g[k]=[(t+e*sign,e)for t,e in v]
    for a in plan:a['imputed']='2000'
    _,t,examples=witness(g,False,plan)
    assert mean(rows)==sum(d for d,u in t.values())/12
    assert [v['q'] for v in examples]==[a['qhi']+1 for a in cells()]
    assert mean(rows)==F(38063123,2841696)
    print('All fixed dates within one day, minimum D',mean(rows),float(mean(rows)))
    return mean(rows)
if __name__=='__main__':run()
