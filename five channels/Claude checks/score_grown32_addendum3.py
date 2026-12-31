"""python -B score_grown32_addendum3.py --score (or --self-test).
Addendum 2 supplies every estimate. Reapply just one fit-width criterion.
"""
import sys, math, json, contextlib, io
sys.dont_write_bytecode=True
import score_grown32 as A
from pathlib import Path

LIMIT=32/math.pi
LOCK=A.F/'RULE_R5_ADDENDUM_3.lock.json'
OLD='width outside [2.5,5]'
NEW='width outside [2.5,32/pi]'

def alternative(row):
    bad=list(row['excluded'])
    if 'w' not in row:
        A.verify(bad,'missing width without a recorded failure')
        return dict(row,excluded=bad)
    w=row['w']
    in_old=w is not None and 2.5<=w<=5
    A.verify(bad.count(OLD)==int(not in_old),'unexpected original width check')
    if not in_old:
        if w is not None and 2.5<=w<=LIMIT:
            bad.remove(OLD)
        else:
            bad[bad.index(OLD)]=NEW
    return dict(row,excluded=bad)

def compare(raw):
    rows=raw['rows']
    A.verify(tuple(rows)==A.NAMES,'lineage order')
    A.verify(A.pool(rows)==raw['gravity'],'original pool mismatch')
    alt={k:alternative(v) for k,v in rows.items()}
    for row in alt.values():
        if not row['excluded']:
            A.verify(row['R']>0 and math.isfinite(row['R']) and 0<=row['sigma_lnR']<math.inf,
                     'incomplete result, withhold both columns')
    table={}
    for k,v in rows.items():
        table[k]={t:v.get(t) for t in ('w','fit_rms_rel','R','sigma_lnR','z','uncorrected_batches')}
        table[k].update(exclusions_2=v['excluded'],exclusions_3=alt[k]['excluded'])
    return dict(addendum_2=raw['gravity'],addendum_3_sensitivity=A.pool(alt),branches=table)

def fixture():
    def row(w,rms=.02,z=1.):
        b=A.exclusions(dict(w=w,fit_rms_rel=rms),dict(k1=z))
        return dict(w=w,fit_rms_rel=rms,R=1.,sigma_lnR=.01,excluded=b)
    cases=[(2.499,False),(2.5,True),(5.,True),(math.nextafter(5.,math.inf),True),
           (7.5,True),(LIMIT,True),(math.nextafter(LIMIT,math.inf),False),(11.,False)]
    for w,ok in cases:
        src=row(w)
        before=json.dumps(src)
        A.verify((not alternative(src)['excluded'])==ok and json.dumps(src)==before,'width boundary or mutation')
    for item in (row(7.,.051),row(7.,z=3.01),dict(excluded=['fit failed'])):
        A.verify(alternative(item)['excluded']==[x for x in item['excluded'] if x!=OLD],'changed other gate')
    for widths,n0,n1 in [((4.,5.),2,2),((4.,8.),1,2),((6.,9.),0,2),((7.,11.),0,1),((12.,11.),0,0)]:
        rows=dict(zip(A.NAMES,map(row,widths)))
        z=compare(dict(rows=rows,gravity=A.pool(rows)))
        A.verify(len(z['addendum_2']['eligible'])==n0 and len(z['addendum_3_sensitivity']['eligible'])==n1,'pooling')
    print('PASS synthetic boundaries, preserved exclusions, immutability and dual verdicts.')

def main():
    A.verify(sys.argv[1:] in (['--score'],['--self-test']),'choose --score or --self-test')
    test=sys.argv[1]=='--self-test'
    if not test and not (A.G/'complete.json').is_file():
        print('Pending. No measurement profiles opened.')
        return
    for p in (A.LOCK,A.CODE,LOCK): A.check_manifest(p)
    if test:
        fixture()
        return
    log=io.StringIO()
    with contextlib.redirect_stdout(log):
        A.main()
    print(log.getvalue(),end='')
    paths=[Path(s) for s in log.getvalue().splitlines() if s.startswith(str(A.F/'SECONDARY_GRAVITY_'))]
    A.verify(len(paths)==1 and paths[0].parent==A.F,'original report location')
    out=paths[0]
    p=out/'secondary.json'
    raw=A.read(p)
    result=compare(raw)
    result.update({k:raw[k] for k in ('analysis_time','shape','monitor_flags','monitors','disagreement','scaling','caution')})
    result.update(original_file=str(p),original_sha256=A.sha(p),sensitivity_lock=A.sha(LOCK),
                  upper_w_2=5.,upper_w_3=LIMIT,early_widths_known=True,
                  status='Sensitivity only. One eligible branch cannot demonstrate replication.')
    A.save(out/'addenda_2_and_3.json',result)
    print('Addendum 2 and Addendum 3 sensitivity, same fits')
    print(json.dumps({k:v for k,v in result.items() if k!='monitors'},indent=2))
if __name__=='__main__': main()
