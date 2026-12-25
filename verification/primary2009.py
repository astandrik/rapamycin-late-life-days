"""Direct check of the archived 2009 workbook against Table 1 and Table S1.
Run on the three local public files listed in primary2009.json. No network access.
"""
import csv,hashlib,json,sys
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as Q
from xml.etree import ElementTree as XML
from zipfile import ZipFile
import openpyxl
base=Path(__file__).resolve().parent
def km(data,level):
    tab=Counter(data);left=len(data);survival=Q(1)
    for t in sorted({day for day,event in data}):
        failures=tab[t,1]
        survival*=Q(left-failures,left)
        if survival<=1-level:return t
        left-=failures+tab[t,0]
    raise ValueError('Quantile not reached')

def run(folder):
    sources=json.loads((base/'primary2009.json').read_text())
    files=[]
    for a in sources:
        p=folder/a['file']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==a['sha256']
        files.append(p)
    workbook,source,supplement=files
    wb=openpyxl.load_workbook(workbook,read_only=True,data_only=True)
    db=defaultdict(list)
    arms=['Control','Rapa_lo','Rapa_mid','Rapa_hi']
    doses=[0,4.7,14,42]
    for r in wb.worksheets[0].values:
        if r[5]in arms:
            assert float(r[6])==doses[arms.index(r[5])]
            for s in ['All',r[2]]:
                db[s,r[3],r[5]].append((int(r[10]),int(r[9])))
    wb.close()
    xml=XML.parse(source)
    rows=[]
    def record(site,sex,v):
        if v[0]=='Controls':group='Control'
        else:group=arms[doses.index(float(v[0].split('(')[1].split(')')[0]))]
        data=db[site,sex,group]
        assert len(data)==int(v[4])
        rows.append(dict(site=site,sex=sex,arm=group,n=len(data),
                  removed=sum(1-e for _,e in data),published_median=int(v[1]),
                  archived_KM_median=km(data,Q(1,2)),published_90=int(v[5]),
                  archived_KM_90=km(data,Q(9,10))))
    for tr in next(xml.iter('table')).iter('tr'):
        v=[''.join(z.itertext()).strip()for z in tr]
        if v[0]in ('Males','Females'):sex=v[0][0].lower()
        elif v[0]=='Controls' or v[0].startswith('Rapamycin ('):record('All',sex,v)
    ns='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    with ZipFile(supplement)as z:root=XML.fromstring(z.read('word/document.xml'))
    for tr in list(root.iter(ns+'tbl'))[3].iter(ns+'tr'):
        v=[''.join(t.text or '' for t in z.iter(ns+'t')).strip()for z in tr.iter(ns+'tc')]
        if not v[0]:continue
        if v[0]=='Controls' or v[0].startswith('Rapa ('):record(site,sex,v)
        else:
            site,raw=v[0].split()
            sex=raw[0].lower()
    assert len(rows)==len(db)==32
    labels=[r for r in rows if r['site']!='All']
    assert sum(v['published_median']==v['archived_KM_median'] for v in labels)==15
    assert sum(v['published_90']==v['archived_KM_90'] for v in labels)==22
    ctrl,=[r for r in rows if r['site']=='All' and r['sex']=='f'and r['arm']=='Control']
    assert (ctrl['published_90'],ctrl['archived_KM_90'])==(1159,1072)
    print('PASS all 32 sample sizes. Table S1 exact median and upper-decile matches 15/24, 22/24.')
    print('Pooled control females: published 1159, archive KM 1072; cause not determined.')
    # Only compare the derived record, never rewrite it during verification.
    with (base/'primary2009.csv').open()as f:
        assert list(csv.DictReader(f))==[{k:str(v)for k,v in r.items()}for r in rows]
if __name__=='__main__':run(Path(sys.argv[1]))
