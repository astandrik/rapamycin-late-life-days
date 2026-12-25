"""Check the finite lemmas and replay two modules with a local Lean 4.37.1 SDK."""
import os,re,subprocess,sys,tempfile
from pathlib import Path

FORMAL=Path(__file__).resolve().parents[1]/'formal'
if len(sys.argv)!=2:raise SystemExit("Give the Lean 4.37.1 installation directory containing bin")
sdk=Path(sys.argv[1]).resolve()
lean=sdk/'bin/lean'
replay=sdk/'bin/leanchecker'
if not lean.is_file() or not replay.is_file():raise SystemExit("SDK not found")
def call(cmd):
    res=subprocess.run(list(map(str,cmd)),cwd=FORMAL,env=env,text=True,capture_output=True)
    text=res.stdout+res.stderr
    print(text,end='')
    if res.returncode!=0 or re.search(r'PANIC at|sorryAx|warning:|error:|internal error',text):
        raise RuntimeError('Lean verification failed')
    return text

with tempfile.TemporaryDirectory(prefix='late-lean-') as tmp:
    env=dict(os.environ,LEAN_PATH=tmp,LEAN_SYSROOT=str(sdk))
    version=call([lean,'--version'])
    if not version.startswith('Lean (version 4.37.1,'):raise RuntimeError('Unexpected compiler')
    specs=[('Window','LateWindow','Checks',{'lower_of_table','finitePrefix',
            'simultaneous','pooling','sortedSwap','wholeCount','realCount','focusCount'}),
           ('Horizon','Horizon','CheckHorizon',{'fixedDate','earlyDate','price'})]
    count=0
    for module,scope,check,expected in specs:
        call([lean,'-o',Path(tmp)/(module+'.olean'),module+'.lean'])
        out=call([lean,check+'.lean'])
        found={}
        for n,axs in re.findall(r"'"+scope+r"\.([\w]+)' depends on axioms:\s*\[([^\]]*)\]",out):
            found[n]=set(x.strip() for x in axs.split(','))
        allowed={'propext','Classical.choice','Quot.sound'}
        if set(found)!=expected or any(ax-allowed for ax in found.values()):
            raise RuntimeError('Unexpected axiom report')
        if 'replaying '+module+' with --fresh' not in call([replay,'--fresh','--verbose',module]):
            raise RuntimeError('Missing fresh replay receipt')
        count+=len(found)
    print('PASS',count,'axiom reports and two fresh kernel replays')
