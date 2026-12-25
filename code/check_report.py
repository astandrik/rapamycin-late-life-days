"""Check printed quantities from CSV, with no imports from the optimizer."""
from pathlib import Path
import csv
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import ceil
ROOT=Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT/name).open() as f:return list(csv.DictReader(f))
def check():
    g=defaultdict(list)
    for a in read('inputs/itp.csv'):
        s,y=a['site'],int(a['year'])
        g[s,y,a['arm']!='Control'].append((int(a['days']),int(a['event'])))
    ct=read('results/cells.csv')
    index=[(v['site'],int(v['year']))for v in ct]
    assert len(index)==len(set(index))==12
    assert sum(len(v) for v in g.values())==5665
    assert sum(int(v['nX'])for v in ct)==832 and sum(int(v['nY'])for v in ct)==1128
    assert sum(int(v['removedX'])for v in ct)==72 and sum(int(v['removedY'])for v in ct)==86
    earliest={(v['site'],int(v['year'])):int(v['qlo'])for v in ct}
    assert min(earliest.values())==1076
    tot=Counter()
    for s,y in index:
        gate=270 if y in (2006,2009) else 600
        for active in (True,False):
            for t,e in g[s,y,active]:
                if t<=gate:tot[active,e]+=1
                if not active and not e and t<=900:tot['by900']+=1
                if not active and not e and s=='TJL' and y in (2006,2009) and t<=791:
                    assert earliest[s,y]==1099
                    tot['by791']+=1
                if not active and e and t>earliest[s,y]:tot['known']+=1
                if (not active and e and s=='TJL' and y in (2006,2009)
                    and t>earliest[s,y]):tot['focus']+=1
    assert tot==Counter({(True,1):27,(False,1):28,(True,0):2,(False,0):10,
                        'by900':70,'by791':56,'focus':5,'known':98})
    # Independent shared-date feasible endpoints and extra-year examples.
    def scenario(low,extra=None,prob=F(9,10),last=2000):
        total=F()
        ages=[]
        for s,y in index:
            weights=Counter()
            def event(t,e,x):
                return t if e or x==low else last
            for (site,year,x),rows in g.items():
                if site==s and year!=y and not x:
                    for t,e in rows:weights[event(t,e,x)]+=F(1,len(rows))
            if extra is not None:
                weights[1100]+=extra
                weights[1700]+=1-extra
            assert sum(weights.values())==16+(extra is not None)
            residual=prob*sum(weights.values())
            for t,wt in sorted(weights.items()):
                residual-=wt
                if residual<=0:break
            ages.append(t)
            for x in (False,True):
                vals=g[s,y,x]
                total+=F(1 if x else -1,len(vals))*sum(
                    min(150,max(0,event(v,e,x)-t)) for v,e in vals)
        return total/12,ages
    assert scenario(True)[0]==F(79438867,5683392)
    assert scenario(False)[0]==F(115599365,2841696)
    adverse,ages=scenario(True,prob=F(19,20),last=1462)
    assert max(t for l in g.values()for t,e in l if not e)<1462
    r95,=[r for r in read('results/sensitivity.csv') if r['spec']=='pct95']
    assert adverse==F(-5220113,3788928)==F(r95['adverse_example'])
    for r in read('results/reference_stress.csv'):
        val,q=scenario(True,F(r['p']))
        assert val==F(r['attained_value']) and q==list(map(int,r['cutoffs'].split()))
    # Site table, scaling and the exact aggregate implications checked in Lean.
    scale=23680800
    for real,tag in [(False,''),(True,'real_')]:
        cc=read('results/'+tag+'count_proof.csv')
        constants=([[-1805661000,1252479150,254677950],[-1790202700,1272603150,255925950]]
                   if real else [[-1798507425,1273834575,272029050],[-1783542475,1292772975,273277050]])
        step=39546936
        cap=8 if real else 7
        slack=17523792 if real else 23680800
        extra=262856880 if real else 217863360
        for r in cc:
            st=int(r['design']=='stratified')
            s=('TJL','UM','UT').index(r['site'])
            n=int(r['at_least_early'])
            k=constants[st][s]+((extra if st else n*step-slack*(s==2))if n else 0)
            assert F(r['site_bound'])*scale==k
            assert ceil(F(k*int(r['scale']),scale))==int(r['scaled_bound'])
            assert int(r['remaining'])==int(r['resolved'])
        assert sum(constants[0])+cap*step-slack>0 and sum(constants[1])+extra>0
        for k in (step,slack,extra,*constants[0],*constants[1]):
            assert str(k) in (ROOT/'formal'/'Window.lean').read_text()
    for v in read('results/landmark.csv'):
        assert F(v['lower_2U_D'])>0 and 0<float(v['D_low'])<=float(v['D_high'])
        assert int(v['sets'])==(1 if v['gates']=='nominal' else 10368)
    print('PASS enrollment, aggregate scales, and nine shared-date calendar examples')
if __name__=='__main__':check()
