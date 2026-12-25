"""Explicit negative examples at the alternative (13-year calibration) boundaries."""
from fractions import Fraction as F
from math import lcm
from collections import Counter
from inputs import ROOT,SITES,TEST,load,write,W,data
from late_days import trio
from calendar_bound import cohort
from levels import LayerCell
from real_days import matching

def run():
    g=data();out=[];lines=[]
    rows=load(ROOT/'results/windows.csv')
    for real in (False,True):
        for st in (False,True):
            grid,design=('real'if real else 'whole'),('stratified'if st else 'pooled')
            block=[v for v in rows if v['grid']==grid and v['design']==design]
            h=min(int(v['cap'])for v in block if v['reference_forced']=='False')
            examples=[]
            exact=F()
            for site in SITES:
                x,c=cohort(site,g,st)
                d=lcm(*[len(b)*len(x[y]) for y in TEST for b in x[y]+[c[y]]])
                lo,_,hi=trio(site,2005,'ref13')
                def solution(q,tag):
                    vec=[]
                    for y in TEST:
                        o=LayerCell(x[y],c[y],q,d,h=h,left=tag)
                        vec.append(o.optimize(0,(int(not real),)*o.m,F(1,2)))
                    return sum(v[0]for v in vec),q,tag,vec
                price,q,tag,vec=min(solution(q,tag)for q in range(lo,hi+1)
                    for tag in ([False,True] if real and q>lo else [False]))
                exact+=F(price,12*d)
                true_q=q-F(1,1000)*int(tag)
                # Put removed reference animals exactly at the proposed
                # crossing or later if recorded later. Verify the first crossing.
                hist=Counter()
                for y,r in c.items():
                    if y in TEST:continue
                    for t,e in r:
                        hist[t if e else max(t,true_q)]+=F(1,len(r))
                assert sum(hist.values())==13
                left=sum(val for t,val in hist.items() if t<true_q)
                assert left<F(117,10)<=left+hist[true_q]
                for y,(_,ell,ns,_,_) in zip(TEST,vec,strict=True):
                    assert all(t<true_q for t,e in c[y] if not e)
                    b=[t for t,e in c[y] if e]
                    b+=[true_q+(F(1,1000)if real else 1)]*ell+[2000]*(len(c[y])-len(b)-ell)
                    for j,(arm,n) in enumerate(zip(x[y],ns,strict=True)):
                        assert n<=sum(1-e for _,e in arm)
                        a=[t for t,e in arm if e]+[2000]*n
                        a+=[t for t,e in arm if not e][n:]
                        examples.append((a,b,true_q,len(x[y])))
                        out.append(dict(grid=grid,design=design,first_cap=h,site=site,year=y,
                              dose_position=j+1,q=true_q,controls_short=ell,active_long=n))
            assert exact==F(block[h-1]['reference_inf'])
            # At each larger cap try the same actual dates. The first
            # counterexample must have negative residual, independent of
            # the limiting calculation. Later widths are checked separately.
            signs=[]
            for H in range(h,301):
                total=F()
                for a,b,q,f in examples:
                    x=[W(v,q,H) for v in a];y=[W(v,q,H) for v in b]
                    delta,net=matching(x,y)
                    total+=(2*net-delta)/(12*f)
                signs.append(total)
            assert signs[0]<0 and all(z<0 for z in signs)
            def record(years,day,before,upper):
                assert before>0 and upper<0
                style='Real times' if real else 'Whole days'
                arm='Separate' if st else 'Pooled'
                lines.append(f'{style} & {arm} & {years} & {day} & '
                             +f'${float(before):+.5f}$ & ${float(upper):+.5f}$'
                             +r' \\')
            j=min(int(v['cap'])for v in block if v['main_forced']=='False')
            record(16,j,F(block[j-2]['lower']),F(block[j-1]['example']))
            record(13,h,F(block[h-2]['reference_inf']),signs[0])
            print(grid,design,h,'largest residual at or above boundary',float(max(signs)),flush=True)
    (ROOT/'boundary.tex').write_text('\n'.join(lines)+'\n')
    write(ROOT/'results'/'reference_examples.csv',out)
if __name__=='__main__':run()
