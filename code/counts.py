"""Count-based sign certificates for the two pairing rules.

A lower bound for 2 U - D, not a probability. All rounding is towards the
next integer in a mass-scaled strict sublevel test. Constants are testable
certificate proposals. Their discovery does not enter the verification.
"""
from calendar_bound import Calendar,witness
from inputs import ROOT,load,data,SITES,TEST,write,F
from collections import Counter
from itertools import product
from math import ceil

BASE={False:dict(TJL=F(-7291,96),UM=F(435499,8096),UT=F(26283,2288)),
      True:dict(TJL=F(-21691,288),UM=F(1325921,24288),UT=F(1821847,157872))}
CONT={False:dict(TJL=F(-305,4),UM=F(214099,4048),UT=F(565951,52624)),
      True:dict(TJL=F(-5443,72),UM=F(217539,4048),UT=F(1706173,157872))}
SLOPE=F(167,100)
def prove_site(rows,site,strata,real=False,h=150):
    a=Calendar(site,rows,strata,F(1,2),(0,0),real,h=h)
    cap=8 if real else 7
    if strata:
        proposals=[0,cap-1] if site=='TJL' else [0]
    else:
        proposals=range(min(cap,sum(a.m))+1)
    out=[]
    for k in proposals:
        # All profiles z with sum(z) >= k dominate some v with sum(v) = k.
        # verify(v) allows any extra zeros, including in earlier years.
        inc=F(0)
        if k:
            if strata:
                inc=F(111,10) if real else F(46,5)
            else:
                inc=SLOPE*k-(F(74,100) if real else 1)*(site=='UT')
        required=(CONT if real else BASE)[strata][site]+inc
        a.count=Counter()
        a.bad=[]
        a.target=ceil(required*a.d)
        tested=0
        for v in product(*(range(min(m,k)+1) for m in a.m)):
            if sum(v)!=k:continue
            tested+=1
            a.verify(True,v)
        assert tested>0 and not a.bad and a.count['resolved']==a.count['remaining']
        out.append(dict(design='stratified' if strata else 'pooled',site=site,at_least_early=k,
                        site_bound=required,increment=inc,scale=a.d,scaled_bound=a.target,
                        requirements=tested,**{key:a.count[key] for key in
                        ('surviving','zero_profiles','lattice','remaining','branches','resolved')}))
    return out
def examples(rows):
    out=[]
    for label,st in [('pooled_break',False),('stratified_break',True),
                     ('global_break',False),('global_break',True)]:
        p=load(ROOT/'inputs'/(label+'.csv'))
        late={('TJL',2009,0):3} if st or label=='global_break' else {}
        r,t,example=witness(rows,st,p,late=late)
        Q={(v['site'],v['year']):v['q'] for v in example}
        affected=[a for a in p if int(a['year']) in TEST]
        early=Counter((a['site'],int(a['year'])) for a in affected
                      if int(a['imputed'])<=Q[a['site'],int(a['year'])])
        focus=[a for a in affected if a['site']=='TJL' and int(a['year']) in (2006,2009)]
        assert (len(affected),len(focus))==(86,64)
        total_late=len(affected)-sum(early.values())
        two_late=len(focus)-early['TJL',2006]-early['TJL',2009]
        assert 2*r<1
        if label=='global_break':assert total_late==80
        else:assert two_late==58+int(st)
        print(label,'stratified',st,'late',total_late,two_late,'ratio',r,float(r))
        out.append(dict(file=label+'.csv',design='stratified' if st else 'pooled',
                        active_at_cap=sum(late.values()),late_of_86=total_late,late_of_64=two_late,
                        D=sum(d for d,u in t.values())/12,U=sum(u for d,u in t.values())/12,
                        ratio=r,decimal='%.10f'%r))
    return out

def run():
    rows=data()
    out=[]
    for st in (False,True):
        for s in SITES:
            out.extend(prove_site(rows,s,st))
    lo=sum(BASE[False].values())+7*SLOPE-1
    focus=sum(BASE[True].values())+F(46,5)
    assert lo>0 and focus>0
    # All removals at or before their own threshold in at least 7 records
    # imply sum(min(k_s,7)) >= 7. Pooling allows all stratified plans.
    # Six or more such records in just the two TJL years imply >=6 at TJL.
    print('Strict global and stratified TJL margins on 12(2U-D)',lo,focus)
    print('All count certificates',len(out),'subproblems',sum(a['requirements']for a in out))
    write(ROOT/'results'/'count_proof.csv',out)
    write(ROOT/'results'/'count_examples.csv',examples(rows))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertion checks required')
    run()
