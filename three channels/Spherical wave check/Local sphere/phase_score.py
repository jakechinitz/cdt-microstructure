from score import *
def analyze():
    rows=[]
    for k in times:
        for i in (0,1):
            r=read(work/f'copy_{i}_{k}'/'phase_repair.json')
            assert r['plan']==sha(work/'SPATIAL.md') and r['script']==sha(work/'phased.py')
            a={tag:np.array(v) for tag,v in r['answers'].items()}
            for tag in ['odd','even']:
                a['angle_'+tag]=a['B_'+tag]-2*np.pi*a['unit_'+tag]
            rows.append(a)
    summary=summarize(rows)
    display(summary)
    b=(json.dumps(dict(results=summary),indent=1,default=lambda x:x.tolist(),allow_nan=False)+'\n').encode()
    p=work/'phase_scores.json'
    if p.exists():assert p.read_bytes()==b
    else:
        with p.open('xb') as f:f.write(b)
if __name__=='__main__':analyze()
