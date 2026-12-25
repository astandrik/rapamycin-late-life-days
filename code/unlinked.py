"""Diagnostic that deliberately gives a new copy of each control to each use.
This enlarged calendar model is not the main feasible set. Whole days only.
"""
from inputs import F,ROOT,write,TEST,SITES,data
from calendar_bound import Calendar
def run():
    g=data();res=[]
    for st in (False,True):
        a=[Calendar(s,g,st,F(1,2),(0,0))for s in SITES]
        cells=[(z.d,cell)for z in a for cell in z.cell]
        # Fractional programming. At zero slope residual, the summed
        # objective lower bound and a choice in every local box agree.
        ratio=F(1,2)
        for it in range(30):
            D=U=F()
            for d,cell in cells:
                _,_,_,delta,net=min(o.optimize(0,(1,)*o.m,ratio) for o in cell.values())
                D+=F(delta,d)
                U+=F(net,d)
            assert D>0
            if U==ratio*D:break
            ratio=U/D
        assert U==ratio*D
        # For the count test use minimum local costs for each exact
        # number of early completions. Costs are nondecreasing.
        costs={0:F()}
        for d,cell in cells:
            m=next(iter(cell.values())).m
            v=[min(F(o.optimize(i,(1,)*(m-i),F(1,2))[0],d)
                   for o in cell.values())for i in range(m+1)]
            assert v==sorted(v)
            new={}
            for i,a0 in costs.items():
                for j,b0 in enumerate(v):
                    new[i+j]=min(new.get(i+j,a0+b0),a0+b0)
            costs=new
        assert len(costs)==87
        k=max(i for i,z in costs.items()if z<=0)
        print('Separate',st,'limit',float(ratio),'necessary',86-k)
        res.append(dict(design='stratified'if st else 'pooled',ratio=ratio,lower='%.10f'%ratio,
                 min_late=86-k,achieved=costs[k],excluded=costs[k+1]))
    write(ROOT/'results'/'unlinked.csv',res)
if __name__=='__main__':run()
