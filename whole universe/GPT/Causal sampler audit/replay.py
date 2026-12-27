from pathlib import Path
import ast,csv,subprocess,collections
rows=[(*ast.literal_eval(z['face']),p) for z in csv.DictReader(open('risk.csv')) if z['k']=='2' for p in z['valid'].split()]
text=''.join('%d %d %s\n'%x for x in rows)
for v in ['before','after']:
    out=subprocess.check_output([Path('sample_'+v+'.exe').resolve(),'../../Free webs 2026-12-26/Whole universe/web1000.txt'],input=text,text=True)
    r=list(csv.DictReader(out.splitlines()))
    assert len(r)==len(rows)
    print(v,len(rows),'moves on',len(set((x,y) for x,y,p in rows)),'edges',collections.Counter((z['forward'],z['reverse'],z['restored']) for z in r))
    with open('sample_'+v+'.csv','x') as f:f.write(out)
