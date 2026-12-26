"""Vary q6 only. Every other squared distance remains at the original value."""
from extract import *
import pairs
here=Path(__file__).resolve().parent
def fix(m,k):
    return k if m==6 else base_len(m,4)
def main():
    stats=[]
    for case in [[o],[o,o],[o,(2,1,3,11)]]:
        w=History(4,39,case)
        stats.append(aggregate(w,34))
        del w;gc.collect()
    pairs.ext=engine.length=fix
    from scipy.optimize import brentq
    def val(x,j):
        return evaluate(stats[j],x)
    def odds(x,j):
        N=5+j
        return math.log(64*N**3)+2*val(x,j)['angular']
    rows=[]
    file=here/datetime.now().strftime('six_%Y%m%d_%H%M%S.csv')
    for d in range(-125,131):
        x=Q(4,3)+Q(d,100)
        try:
            r=[val(x,j) for j in range(3)]
        except (ValueError,AssertionError,np.linalg.LinAlgError):
            continue
        rows.append(dict(delta=d/100,q6=float(x),single=r[0]['angular'],repeated=r[1]['angular'],overlap=r[2]['angular'],single_volume=r[0]['V4'],double_volume=r[1]['V4'],single_logratio=odds(x,0),double_logratio=odds(x,1)))
        if d%5==0:print(d,*(round(float(z['angular']),4) for z in r),flush=True)
    for a,b in zip(rows,rows[1:]):
        for j,key in enumerate(['single_logratio','double_logratio']):
            if a[key]*b[key]<0:
                print('threshold',key,brentq(lambda x:odds(x,j),a['q6'],b['q6']))
    write(file,rows)
if __name__=='__main__':main()
