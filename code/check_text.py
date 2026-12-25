"""Check manuscript transcriptions, certificate fractions and selected controls."""
from pathlib import Path
from fractions import Fraction as F
from math import floor
import csv,re
ROOT=Path(__file__).resolve().parents[1]
def table(name):
    with (ROOT/'results'/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def tex(name):
    return ' '.join((ROOT/(name+'.tex')).read_text().split())
def show(n):return f'{int(n):,}'
def latex(v):
    q=F(v)
    return r'\frac{'+str(q.numerator)+'}{'+str(q.denominator)+'}'
def scan(name,values):
    s=tex(name)
    for v in values:
        assert v in s,(name,v)
def run():
    cells=table('cells')
    for y in (2005,2006,2009,2015):
        a,b=[sum(int(x[k])for x in cells if int(x['year'])==y)for k in ('nX','nY')]
        assert re.search(fr'{y} & [^&]+ & [^&]+ & {a} & {b}',tex('evidence'))
    sel={v['spec']:v for v in table('sensitivity')}
    a=sel['all']
    scan('paper',['%.2f'%float(a[k])for k in ('low','high')])
    scan('evidence',[latex(a[k])for k in ('exact_low','exact_high')])
    scan('evidence',['%.2f'%float(a[k]) for k in ('active','control','KM')])
    scan('evidence',['%.2f'%(100*float(a[k]))for k in ('p','s')])
    scan('evidence',['%.2f'%float(sel['only_'+str(y)]['low'])for y in (2005,2006,2009,2015)])
    scan('evidence',['%.2f'%min(float(v['low'])for k,v in sel.items()if k.startswith('omit_reference'))])
    scan('windows',[str(F(sel['pct95']['adverse_example']))])
    ext=table('external_caps')
    assert [(v['min_D'],v['nonpositive'])for v in ext]==[('-851/1326','2'),('12851/1326','0')]
    ex=table('external')
    for v in ex:
        if v['sex']=='f':
            scan('evidence',['%.2f'%float(v[k])for k in ('split_min','split_max')])
            if v['arm']=='R':scan('evidence',['%.2f'%float(v[k])for k in ('split_avg','ITP_D','min_U')])
            else:scan('evidence',[show(v['nonpositive'])])
    scan('evidence',['-851/1326','12851/1326'])
    assert F(table('landmark')[-1]['other_year_grid'])>F(1071,10000)
    scan('adjacent',['0.1071'])
    paths=table('windows')
    tablecode=tex('windows')
    for real in (False,True):
        times='Real times'if real else 'Whole days'
        for d in ('pooled','stratified'):
            ds='Pooled'if d=='pooled' else 'Separate'
            ratios=[r for r in table('real_proof'if real else d+'_proof')if r['design']==d]
            ratios0=ratios[0]
            v=F(ratios0['infimum'if real else 'ratio'])
            scan('projection',[str(v) if real else latex(v)])
            if real:
                exam=[r for r in table('real_examples')if r['design']==d]
                k=next(r['late_of_86']for r in exam if r['template']=='global')
                j=next(r['late_of_64']for r in exam if r['template']=='focus')
            else:
                exam=[r for r in table('count_examples')if r['design']==d]
                k=next(r['late_of_86']for r in exam if r['file']=='global_break.csv')
                j=next(r['late_of_64']for r in exam if r['file']!='global_break.csv')
                scan('audit',['%.4f'%float(F(ratios0['D']))])
            assert f'{times} & {ds} & {100*float(v):.4f}\\% & {k} & {j}' in tex('evidence')
            def first(kind):
                return min(int(r['cap'])for r in paths if r['design']==d and
                  r['grid']==('real' if real else 'whole') and r[kind+'_forced']=='False')
            assert f"{times} & {ds} & {first('main')} & {first('reference')}" in tablecode
            def check_counts(items):
                t,u=[show(sum(int(r[k])for r in items))for k in ('remaining','branches')]
                scan('audit',[f' & {t} & {u} & 0'])
            check_counts(ratios)
            check_counts(table('real_count_proof' if real else 'count_proof'))
    for v in table('landmark'):
        def trunc(k,f=1):
            return '%.3f'%(floor(1000*f*F(v[k]))/1000)
        scan('eligibility',[" & "+trunc('D_low')+" & "+trunc('lower_2U_D')+" & "+trunc('ratio_lower',100)+r'\%'])
    for v in table('no_left'):
        assert v['no_left_codes']=='True' and int(v['unresolved'])==0 and F(v['minimum_slack'])>0
    for v in table('one_day'):
        scan('context',['%.4f'%(100*float(F(v['ratio'])))])
        scan('audit',[v['ratio']])
    stress={v['fraction']:v for v in table('reference_stress')}
    scan('audit',[stress['critical']['p'],stress['half']['bound']])
    glued='\n'.join(p.read_text()for p in ROOT.glob('*.tex'))
    score=table('independent')
    for k in ['roots','pair_out','cost_out','q','vector_out','z','rest','orders']:
        total=sum(int(v[k])for v in score)
        if k!='orders':scan('independent',[show(total)])
    assert sum(int(v['q'])*int(v['vectors_per_root']) for v in score)==138065632
    assert len(score)==26 and not any(int(v['miss'])for v in score)
    assert len(table('concave'))==114 and len(table('fixed_plans'))==18
    scan('plans',[latex(F(50803,24288)),latex(F(13395025,3788928))])
    for width,n in ((120,16),(150,13)):
        a=[F(v['per_day']) for v in table('simple_bound') if int(v['reference_years'])==n]
        assert len(a)==width and min(a)>0
        scan('plans',[str(min(a))])
    scan('valuation',[latex(F(84691,1033344)),latex(F(49551389,3788928))])
    tail=table('value_bound')
    top=sum(F(v['maximum']) for v in tail)/12
    assert len(tail)==12 and top==F(4220807,11366784)
    scan('increment',[latex(top),latex(F(360401,4561920))])
    scan('valuation',['0.031'])
    red=table('omit2009')
    assert sum(int(r['nx'])for r in red)==424 and sum(int(r['ny'])for r in red)==848
    for k in ['D_floor','D_ceil']:
        scan('archive',[str(sum(F(r[k])for r in red)/9)])
    scan('archive',[str(sum(2*F(r['U_example'])-F(r['D_example'])for r in red)/9)])
    labels=re.findall(r'\\label\{(.*?)\}',glued)
    cites={key for v in re.findall(r'\\cite\{(.*?)\}',glued)for key in v.split(',')}
    refs=re.findall(r'\\bibitem\{(.*?)\}',glued)
    assert len(set(labels))==len(labels)
    assert set(re.findall(r'\\ref\{(.*?)\}',glued))<=set(labels)
    assert len(set(refs))==len(refs) and set(refs)==cites
    print('PASS manuscript tables, key numerical claims, references',len(refs))
if __name__=='__main__':run()
