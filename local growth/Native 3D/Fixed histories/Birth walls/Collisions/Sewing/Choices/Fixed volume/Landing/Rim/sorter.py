from pathlib import Path
import json
from collections import Counter,defaultdict
here=Path(__file__).resolve().parent
def get(n):
    f=sorted(here.glob(f'stars_*/n{n}.json'))[-1]
    r=json.loads(f.read_text())
    return {(t,h,l,a,d,tuple((ix,tuple(q)) for ix,q in form)):count for t,h,l,a,d,form,count in r['rows']}
def coeff(v,ix):
    return (v[ix+2]-2*v[ix+1]+v[ix])/2
if __name__=='__main__':
    R=[get(n) for n in range(3,8) if list(here.glob(f'stars_*/n{n}.json'))]
    for i in range(len(R)-2):
        groups=defaultdict(list);terms=defaultdict(float)
        for z in set().union(*R):
            v=[r.get(z,0) for r in R];k=coeff(v,i)
            t,h,l,a,d,form=z
            terms['all']+=k*a*d
            if k:
                groups[t].append((round(k*a*d,6),z,v))
                terms[('face',h)]+=k*a*d;terms[('front',l)]+=k*a*d;terms[('star',t)]+=k*a*d
        print(i+3,[(k,len(v)) for k,v in groups.items()],dict(terms))
        if i==len(R)-3:
            for t,rows in groups.items():
                print(t,Counter(tuple(v) for s,z,v in rows).most_common(15))
                if t==1:
                    for s,z,v in sorted(rows,key=lambda x:-abs(x[0]))[:6]:print(s,z[:5],v,z[5][:1])
