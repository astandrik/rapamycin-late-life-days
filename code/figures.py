"""Optional, from the CSV tables. Vector text and paths, no external artwork."""
from inputs import ROOT,load
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

ink='#163549'; teal='#006C69'; amber='#A64620'; grey='#536977'
faint='#DBE6EA';pale='#EDF4F5'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8.2,'text.color':ink,
    'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'pdf.fonttype':42,
    'pdf.compression':8,'axes.spines.top':False,'axes.spines.left':False,
    'axes.spines.right':False,'axes.edgecolor':faint,'axes.linewidth':.6,
    'xtick.major.size':0,'ytick.major.size':0,'lines.solid_capstyle':'round'})
def save(fig,key):
    fig.savefig(ROOT/'figures'/(key+'.pdf'),metadata={'CreationDate':None,'ModDate':None,
                'Creator':'Anton Standrik','Title':key})
    plt.close(fig)
def impacts():
    rows=load(ROOT/'results/cells.csv')
    f=plt.figure(figsize=(5.75,3.68))
    ax=f.add_axes([.022,.136,.954,.842])
    ax.set_xlim(-138,88);ax.set_ylim(-2.25,13.85)
    ax.set_xticks([-40,-20,0,20,40,60,80]);ax.set_yticks([])
    ax.spines['bottom'].set_bounds(-42,84)
    for t in ax.get_xticks():
        ax.vlines(t,-2.25,12.1,color=ink if t==0 else faint,lw=.8 if t==0 else .48)
    for x,text in [(-137,'Site'),(-114,'Year'),(-94,'Removed / total'),(-41,'Window gain per mouse (days)')]:
        ax.text(x,13.1,text,ha='left',va='center',weight='bold',size=7.7)
    ax.text(-94,12.37,'Rapa',size=7.1,color=grey)
    ax.text(-70,12.37,'Control',size=7.1,color=grey)
    for y in [7.88,3.53,-.82]:
        ax.hlines(y,-137,84,color=faint,lw=.6)
    for i,r in enumerate(rows):
        y=11.55-i-(i//4)*.35
        a,b,c=[float(r[j]) for j in ['low','high','KM']]
        col=teal if a>0 else amber
        if i%4==0:ax.text(-137,y,r['site'],weight='bold',va='center',ha='left')
        ax.text(-114,y,r['year'],va='center',ha='left',size=7.9)
        for key,x in [('X',-94),('Y',-70)]:
            ax.text(x,y,r['removed'+key]+'/'+r['n'+key],ha='left',va='center',
                    color=col if a<0 else grey,size=7.6)
        ax.plot([a,b],[y,y],color=col,lw=1.55)
        ax.vlines([a,b],y-.15,y+.15,color=col,lw=.95)
        ax.scatter([c],[y],s=24,color=col,edgecolor='white',lw=.6,zorder=4)
    r=load(ROOT/'results/sensitivity.csv')[0]
    ax.text(-137,-1.56,'All 12 cells',va='center',weight='bold',size=8.3)
    a,b,c=[float(r[j])for j in ('low','high','KM')]
    ax.plot([a,b],[-1.56]*2,color=ink,lw=2.4)
    ax.scatter([c],[-1.56],marker='D',s=28,edgecolor='white',lw=.55,color=ink,zorder=5)
    ax.text(-137,-4.06,'Lines show attainable ranges. Points show Kaplan–Meier estimates.',
            color=grey,size=7.55)
    save(f,'itp')
def external():
    rows=load(ROOT/'results/external_by_age.csv')
    fig,axs=plt.subplots(1,2,figsize=(5.72,2.48),sharey=True)
    fig.subplots_adjust(left=.09,right=.99,top=.81,bottom=.24,wspace=.14)
    for ax,title,arm,col in zip(axs,('Continuous','Intermittent'),'RA',(teal,amber)):
        tab=[v for v in rows if v['sex']=='f'and v['arm']==arm]
        x=[int(v['q']) for v in tab]
        a=[float(v['low'])for v in tab];b=[float(v['high'])for v in tab]
        for h in (0,20,40,60,80):
            ax.axhline(h,color=grey if h==0 else faint,lw=.7)
        ax.vlines(x,a,b,color=col,lw=1.2)
        ax.scatter(x,a,marker='o',color=col,s=12.5,zorder=3,lw=0)
        ax.scatter(x,b,marker='o',facecolor='white',edgecolor=col,s=11,zorder=3,lw=.68)
        ax.set_xlim(795,1025);ax.set_ylim(-16,85)
        ax.set_title(title,fontsize=9.2,weight='bold',color=col,loc='left',pad=7)
        ax.set_xticks([810,860,910,960,1010]);ax.set_yticks([0,20,40,60,80])
    fig.text(.012,.52,'Gain (days)',rotation=90,va='center',size=8)
    fig.text(.53,.048,'Threshold learned from 26 controls (days)',ha='center')
    save(fig,'splits')
def stress():
    a=load(ROOT/'results/sensitivity.csv')
    b=load(ROOT/'results/blocks.csv')
    fig,(p,q)=plt.subplots(1,2,figsize=(5.72,2.55))
    fig.subplots_adjust(left=.062,right=.98,top=.80,bottom=.255,wspace=.285)
    z=[v for v in a if v['spec'].startswith('H')]
    h=[int(v['spec'][1:])for v in z]
    lo,mid,hi=[[float(v[k])for v in z] for k in ('low','KM','high')]
    for ax,title in [(p,'A   Alternative windows'),(q,'B   Dependence sensitivity')]:
        ax.set_title(title,fontsize=8.6,weight='bold',loc='left',color=ink,pad=10)
        ax.axhline(0,lw=.7,color=grey)
        ax.set_axisbelow(True);ax.grid(axis='y',color=faint,lw=.5)
    p.set_xticks([30,90,150,210,300])
    p.vlines(h,lo,hi,color=teal,lw=1.35)
    p.scatter(h,mid,s=18,color=teal,zorder=4)
    p.set_ylim(-1,57)
    p.set_xlabel('Window length (days)',labelpad=7)
    o=[v for v in b if v['estimand']=='translated' and v['inverse_level']=='20']
    x=[int(v['block'])for v in o]
    for k,lab,m,c,style in [('lower','Product mixture','o',teal,'-'),
                             ('hoeffding','Hoeffding','^',amber,'--')]:
        q.plot(x,[float(v[k])for v in o],marker=m,ls=style,color=c,label=lab,ms=3.75,lw=1.15)
    q.legend(fontsize=7.1,handlelength=1.2,loc='upper right',frameon=False,borderaxespad=.05)
    q.set_xticks([1,2,3,4,5,6,8,12]);q.set_yticks([-10,-5,0,5,10])
    q.set_ylim(-15.5,12)
    q.set_xlabel('Maximum block size',labelpad=7)
    save(fig,'robustness')
if __name__=='__main__':
    impacts();external();stress()
