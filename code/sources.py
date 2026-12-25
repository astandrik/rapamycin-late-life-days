"""Re-extraction from 18 hash-pinned public workbooks. Requires openpyxl."""
import hashlib,json,sys
from collections import Counter
from pathlib import Path
import openpyxl
from inputs import ROOT,YEARS,SITES,ARMS,TEST,load
def read(source,folder):
    path=folder/source['file']
    assert hashlib.sha256(path.read_bytes()).hexdigest()==source['sha256']
    return openpyxl.load_workbook(path,read_only=True,data_only=True)
def verify_or_materialize(file, header, values, digest, build):
    """Keep the reviewed ordering and never replace a different local file."""
    import csv, io
    stream=io.StringIO()
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(header.split(','))
    w.writerows(values)
    data=stream.getvalue().encode('utf-8')
    if hashlib.sha256(data).hexdigest()!=digest:
        raise ValueError('Regenerated CSV does not match the pinned snapshot')
    if file.exists():
        if file.read_bytes()!=data: raise ValueError('Existing CSV differs: '+file.name)
    elif build:
        with file.open('xb') as out: out.write(data)
    else:
        raise FileNotFoundError('Run code/sources.py RAW_DIR --build first')

def main(path,build=False):
    home=ROOT/'inputs'
    seen={}
    repeats=[]
    rows=[]
    info=json.loads((home/'itp_sources.json').read_text())
    assert tuple(s['year'] for s in info)==YEARS
    for source in info:
        wb=read(source,path)
        year=source['year']
        values=wb.worksheets[0].values
        head=next(values)
        assert head[1:6]==('cohort','site','sex','id','group') and head[8:10]==('status','dead')
        assert head[10] in ('age','age(days)')
        for raw in values:
            if all(v is None for v in raw[:11]):continue
            pop,group,site,sex,rid,arm,dose,start,status,flag,days=raw[:11]
            assert str(group)=='C'+str(year) and site in SITES and sex in ('f','m') and rid
            assert (status,flag) in (('removed',0),('dead',1))
            assert int(days)==days and days>=0
            k=(year,rid)
            if k in seen:
                assert seen[k]==raw[:11]
                repeats.append((year,rid,sex,arm))
                continue
            seen[k]=raw[:11]
            if sex=='f' and (arm=='Control' or arm in ARMS.get(year,())):
                rows.append((year,site,arm,int(days),int(flag)))
        wb.close()
    assert len(seen)==36973 and repeats==[(2020,'JL21949','m','THIO')]*2
    # Retain source ID order within each year, then omit identifiers.
    ordered=[(year,r[2],r[5],int(r[10]),int(r[9])) for (year,_),r in sorted(seen.items())
             if r[3]=='f' and (r[5]=='Control' or r[5] in ARMS.get(year,()))]
    verify_or_materialize(home/'itp.csv','year,site,arm,days,event',ordered,
                          'd77160c00135601f7a90e1fabc908e953071a4b27f6d441f0a688913aae90cc1',build)
    itp=[(int(a['year']),a['site'],a['arm'],int(a['days']),int(a['event'])) for a in load(home/'itp.csv')]
    assert Counter(rows)==Counter(itp)
    # The paper reports sample sizes for both sexes. Its narrative status
    # counts do not identify which female records have which removal reason.
    c09=[t for (year,rid),t in seen.items() if year==2009 and
         (t[5]=='Control' or t[5] in ARMS[2009])]
    counts=Counter((t[3],t[5]) for t in c09)
    for sex,control,dose in [('f',280,136),('m',300,156)]:
        assert counts[sex,'Control']==control
        assert all(counts[sex,k]==dose for k in ARMS[2009])
    assert len(c09)==1456
    assert sum(not t[9]for t in c09)==156
    assert sum(t[2]=='TJL' and not t[9]for t in c09)==102
    assert sum(t[2]=='TJL' and not t[9] and t[3]=='f'for t in c09)==92
    print('C2009 concurrent controls and rapamycin',len(c09),'rows. Removals overall / TJL / TJL female: 156 / 102 / 92')
    assert len(set(r[4] for r in seen.values() if r[3]=='f' and
                   (r[5]=='Control' or r[5] in ARMS.get(int(r[1][1:]),()))))==len(itp)
    print('ITP',len(seen),'distinct records,',len(repeats),'duplicate rows excluded,',len(rows),'female matches')
    print('Numbers by exposure and event',Counter((r[2]=='Control',r[4]) for r in rows))
    other=json.loads((home/'c3_source.json').read_text())
    wb=read(other,path)
    result=[]
    for sex,sheet in zip('mf',wb.worksheets[:2],strict=True):
        assert sheet.title.lower().startswith({'m':'male','f':'female'}[sex])
        raws=sheet.values
        assert next(raws)[:5]==('Mouse ID','Age (days)','Control','Intermittent','Continuous')
        ids=set()
        for row in raws:
            rid,age,*flags=row[:5]
            assert sorted(v for v in flags if v is not None)==[1]
            arm='CAR'[flags.index(1)]
            assert rid and (arm,rid) not in ids and int(age)==age and age>0
            ids.add((arm,rid))
            # No censor indicator is given in Table S2. These are recorded ages.
            result.append((sex,arm,int(age),1))
    wb.close()
    verify_or_materialize(home/'c3.csv','sex,arm,day,event',result,
                          'e31980f2195cbea58f809c61959774093379307c0c788945ee547e8ea6f3c16c',build)
    ex=[(a['sex'],a['arm'],int(a['day']),int(a['event'])) for a in load(home/'c3.csv')]
    assert Counter(ex)==Counter(result) and len(ex)==309
    print('C3B6F1',len(ex),'age matches',Counter((s,g) for s,g,t,e in result))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertion checks required')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw',type=Path)
    parser.add_argument('--build',action='store_true',help='Create missing local CSVs after checking their hashes')
    args=parser.parse_args()
    main(args.raw,args.build)
