"""Terminal subinterval checks for shared nonnegative concave day values.

Use the same site constraints as at width 150. The early widths already
satisfy strict majority for every calendar. The continuous bridge in the
manuscript then covers all nonintegral widths in between.
"""
from fractions import Fraction as F
from inputs import ROOT,SITES,TEST,data,load,write
from counts import prove_site
from calendar_bound import Calendar
from collections import Counter

def run():
    records=data()
    widths=load(ROOT/'results/windows.csv')
    assert len(widths)==1200
    assert all(F(r['main_D_floor'])>0 and F(r['reference_D_floor'])>0 for r in widths)
    bounds=load(ROOT/'results/cells.csv')
    max_span=max(max(int(r['qhi']) for r in bounds if r['site']==s)-
                 min(int(r['qlo']) for r in bounds if r['site']==s)for s in SITES)
    assert max_span==75
    for a in bounds:
        s=a['site'];y=int(a['year'])
        assert all(t<int(a['qlo']) for (site,year,_),z in records.items()
                   if (site,year)==(s,y) for t,e in z if not e)
    direct=load(ROOT/'results/simple_bound.csv')
    assert len(direct)==270 and all(F(t['per_day'])>0 for t in direct)
    summary=[]
    for real in (False,True):
        grid='real' if real else 'whole'
        for st in (False,True):
            design='stratified' if st else 'pooled'
            path=[v for v in widths if v['grid']==grid and v['design']==design]
            assert [int(v['cap']) for v in path]==list(range(1,301))
            stop=next(int(v['cap'])for v in path if F(v['example'])<0)
            assert stop>120 and all(F(v['lower'])>0 for v in path[:stop-1])
            assert all(F(v['example'])<0 for v in path[stop-1:])
            items=load(ROOT/'results'/('real_proof.csv' if real else design+'_proof.csv'))
            coeff={v['site']:v for v in items if v['design']==design}
            r=F(coeff['UM']['infimum' if real else 'ratio'])
            assert 0<r<F(1,2)
            assert sum(F(v['margin'])for v in coeff.values())==0
            for h in range(stop,150):
                for s in SITES:
                    a=Calendar(s,records,st,r,(0,0),real,h)
                    scale=a.d*r.denominator
                    rhs=F(coeff[s]['margin'])*scale
                    assert rhs.denominator==1
                    # Force strictness at one site, in units of the lower-bound grid.
                    a.target=int(rhs)+int(s=='UM')
                    budget=a.verify(True)
                    assert not a.bad and budget['remaining']==budget['resolved']
                    cnt=prove_site(records,s,st,real,h)
                    assert all(c['remaining']==c['resolved']for c in cnt)
                    summary.append(dict(grid=grid,design=design,cap=h,site=s,slope=r,
                        scaled_threshold=a.target,scale=scale,certified=F(a.target,scale),
                        ratio_leaves=budget['branches'],count_tests=len(cnt),
                        count_vectors=sum(c['requirements'] for c in cnt),
                        count_leaves=sum(c['branches'] for c in cnt)))
                assert sum(v['certified']for v in summary[-3:])>0
            print(grid,design,'additional integer widths',stop,'to 149 verified',flush=True)
    assert len({(r['grid'],r['design'],r['cap'],r['site'])for r in summary})==len(summary)==114
    write(ROOT/'results/concave.csv',summary)
    print('PASS terminal site tests',len(summary),'count vectors',sum(v['count_vectors']for v in summary))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run()
