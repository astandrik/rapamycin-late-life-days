from inputs import ROOT,load
rows=[r for r in load(ROOT/'results/blocks.csv') if r['estimand']=='translated']
lines=[]
for m in (1,2,3,4,5,6,8,12):
    v={int(r['inverse_level']):r for r in rows if int(r['block'])==m}
    values=[v[20]['hoeffding']]+[v[j]['lower']for j in (20,60,120)]
    lines.append(str(m)+' & '+' & '.join('$%.2f$'%float(a)for a in values)+r' \\')
(ROOT/'blockrows.tex').write_text('\n'.join(lines)+'\n')
