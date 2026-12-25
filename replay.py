"""Recompute the accompanying tables without modifying the submitted copy."""
import argparse,csv,math,shutil,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def compare(p,q):
    if p.read_bytes()==q.read_bytes():return 'identical'
    if p.name!='blocks.csv':raise ValueError('Mismatch '+p.name)
    # The product-statistic table uses platform libm.
    with p.open() as u,q.open() as v:
        for i,(a,b) in enumerate(zip(csv.DictReader(u),csv.DictReader(v),strict=True),2):
            assert list(a)==list(b)
            for k,x in a.items():
                if k in ('product_at_zero','lower','hoeffding'):
                    assert math.isclose(float(x),float(b[k]),abs_tol=2e-9,rel_tol=2e-10),(i,k)
                else:assert x==b[k],(i,k)
    return 'within tolerance'

def execute(cmd,path):
    print('Running',Path(cmd[0]).name,cmd[-1],flush=True)
    subprocess.run(cmd,cwd=path,check=True)

def run(work,args):
    for name in ('code','inputs','formal'):
        shutil.copytree(ROOT/name,work/name)
    for p in ROOT.glob('*.tex'):
        if p.name not in ('blockrows.tex','boundary.tex'):shutil.copyfile(p,work/p.name)
    (work/'results').mkdir()
    def python(script,*a):
        execute([sys.executable,'-B',str(work/'code'/script),*a],work)
    if args.raw:
        python('sources.py',str(args.raw.resolve()),'--build')
    elif not all((work/'inputs'/f).is_file() for f in ('itp.csv','c3.csv')):
        raise SystemExit('Prepare inputs with python3 -B code/sources.py RAW_DIR --build or supply --raw RAW_DIR. See DATA.md.')
    tasks=['test_levels','test_calendar','late_days','reference_stress','external',
           'statistics_check','landmark','blockrows','certify','unlinked',
           'simple_bound','fixed_plans','check_fixed','test_interpolation']
    if not args.short:tasks+=['counts','real_days','date_sensitivity','test_tags','check_report','window_path','window_examples','test_extensions','concave','chord','value_bound','omit2009','independent','check_text']
    for script in tasks:python(script+'.py')
    expected={p.name for p in (ROOT/'results').glob('*.csv')}
    if args.short:expected-={'count_proof.csv','count_examples.csv','real_count_proof.csv',
                              'real_examples.csv','real_proof.csv','real_dates.csv','windows.csv','reference_examples.csv','no_left.csv','one_day.csv','concave.csv','independent.csv','chord.csv','value_bound.csv','omit2009.csv'}
    built={p.name for p in (work/'results').glob('*.csv')}
    assert built==expected,(built^expected)
    for name in sorted(built):
        print(name,compare(ROOT/'results'/name,work/'results'/name))
    assert compare(ROOT/'blockrows.tex',work/'blockrows.tex')=='identical'
    if not args.short:
        assert compare(ROOT/'boundary.tex',work/'boundary.tex')=='identical'
    print('PASS',len(built),'tables and manuscript rows', 'SHORT' if args.short else 'FULL')

if __name__=='__main__':
    if sys.version_info<(3,10) or not __debug__:raise SystemExit('Use Python 3.10+ without -O')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,help='New folder to keep the replay')
    parser.add_argument('--raw',type=Path,help='Optional folder with 18 pinned XLSX files, needs openpyxl')
    parser.add_argument('--short',action='store_true',help='Skip count certificates and real completions')
    args=parser.parse_args()
    if args.work:
        work=args.work.resolve()
        if work==ROOT or ROOT in work.parents:raise SystemExit('Select a new location outside this folder')
        work.mkdir(parents=True,exist_ok=False)
        run(work,args)
    else:
        with tempfile.TemporaryDirectory(prefix='late-window-') as path:
            run(Path(path),args)
