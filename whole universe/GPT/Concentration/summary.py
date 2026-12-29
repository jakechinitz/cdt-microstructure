import csv
import numpy as np
def summarize():
    def table(name):return list(csv.DictReader(open(name+'.csv')))
    for mode in ['turn','prior']:
        z=[x for x in table('means') if x['mode']==mode]
        print(mode)
        for k in ['share','iat','high','runs','longest','changed','total','gain','loss','accepted']:
            if not z[0][k]:continue
            a=np.array([float(r[k]) for r in z])
            print(k,round(a.mean(),5),round(a.sum(),5),np.round(a,3))
        u=[x for x in table('seams') if x['mode']==('turn' if mode=='turn' else 'Local mixing')]
        for f in [lambda z:int(z['verified']),lambda z:int(z['disjoint']),lambda z:int(z['union'])/int(z['spatial']),lambda z:int(z['largest'])/int(z['pieces'])]:
            a=np.array(list(map(f,u)))
            print('min median max',a.min(),np.median(a),a.max())
        assert all(r['disjoint']==r['components'] for r in u)
if __name__=='__main__':summarize()
