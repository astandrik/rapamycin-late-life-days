"""Witnesses give upper bounds. Independent integer searches exclude all improvements."""
from calendar_bound import *

def run(strata):
    label="stratified" if strata else "pooled"
    rows=data()
    plan=load(ROOT/'inputs'/('stratified.csv' if strata else 'candidate.csv'))
    late={}
    if strata:
        for a in load(ROOT/'inputs/cap.csv'):
            y=int(a['year'])
            late[a['site'],y,ARMS[y].index(a['arm'])]=int(a['late'])
    ratio,totals,details=witness(rows,strata,plan,late=late)
    cert=[]
    D,U=[sum(v)/12 for v in zip(*totals.values())]
    assert 0<U<D and ratio==U/D
    print(label,'D',D,'U',U,'ratio',ratio,float(ratio))
    for s in SITES:
        a=Calendar(s,rows,strata,ratio,totals[s])
        counts=a.verify(True)
        margin=totals[s][1]-ratio*totals[s][0]
        print(s,dict(counts),'unresolved',len(a.bad))
        if a.bad:
            print('unresolved minimum',min(a.bad)[0:3])
            raise ArithmeticError(s)
        cert.append(dict(design=label,site=s,ratio=str(ratio),D=str(D),U=str(U),
                         site_sum_D=str(totals[s][0]),site_sum_U=str(totals[s][1]),margin=str(margin),
                         **{k:counts[k] for k in ('raw','surviving','zero_profiles','lattice',
                                                    'remaining','branches','resolved')}))
    assert sum(F(v['margin']) for v in cert)==0
    write(ROOT/'results'/(label+'_witness.csv'),details)
    write(ROOT/'results'/(label+'_proof.csv'),cert)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertion checks required')
    for strata in [False,True]:
        run(strata)
