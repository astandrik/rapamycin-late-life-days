"""Deliberately corrupt temporary copies. Requires SciPy for the last test."""
import tempfile,shutil,subprocess,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def check(kind,filename,src,target,program):
    with tempfile.TemporaryDirectory() as d:
        t=Path(d)/'study';shutil.copytree(root,t,ignore=shutil.ignore_patterns('.git','__pycache__'))
        f=t/filename
        raw=f.read_text();assert src in raw
        f.write_text(raw.replace(src,target,1))
        q=subprocess.run([sys.executable,'-B',str(t/program)],cwd=t,capture_output=True,text=True)
        if not q.returncode or "AssertionError" not in q.stderr:
            print(kind,q.returncode,q.stdout[:80],q.stderr[-150:]);raise ValueError()
        print(kind,'rejected as expected',q.stderr.splitlines()[-1][:74])
check('ratio transcription','evidence.tex','47.8571','47.8581','code/check_text.py')
check('reported eligibility lower endpoint','eligibility.tex','0.973 &','0.993 &','code/check_text.py')
check('window boundary','windows.tex','141 & 160','142 & 160','code/check_text.py')
check('missing third layer facet','code/levels.py','a[0]-d) for i,j','-d) for i,j','code/test_levels.py')
check('incompatible projected ages','code/calendar_bound.py','at_x=max(own,prior) if self.real else first[x]','at_x=first[x]','code/test_tags.py')
check('certificate coefficient','formal/Window.lean','-1798507425','-1798507426','code/check_report.py')
check('witness data corruption','inputs/stratified.csv','1155','1180','code/check_transport.py')
check('fixed plan stratum mass','results/fixed_pairs.csv','TJL,2005,Rapa,14,1,22,1',
      'TJL,2005,Rapa,14,1,22,2','code/check_fixed.py')
check('stronger utility coefficient','code/value_bound.py','F(31,1000)','F(32,1000)',
      'code/value_bound.py')
check('ignored UT precedence cut','code/chord.py','if a==b:return True','if a==a:return True',
      'code/chord.py')
check('root accounting','results/independent.csv','302588,81447,221136',
      '302587,81447,221136','code/check_text.py')
check('omission example sign','archive.tex','-1445981/35521200','+1445981/35521200',
      'code/check_text.py')
