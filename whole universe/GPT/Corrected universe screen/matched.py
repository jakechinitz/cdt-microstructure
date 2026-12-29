from launch import *
import itertools, csv
def wide(k,a,b,fn):
    w=a+b
    with open(fn,'x') as f:
        for t,i,j in itertools.product(range(k),range(a),range(b)):
            s=sorted([i,(i+1)%a,a+j,a+(j+1)%b])
            for r in range(4):
                v=[w*t+x for x in s[:r+1]]+[w*((t+1)%k)+x for x in s[r:]]
                print(*v,*(int(x//w!=y//w) for x,y in itertools.combinations(v,2)),file=f)
def job(k):
    name=f'match{k}';args=[str(Path('screen.exe').resolve()),'2048',str(k),str(47093+499*k),'2000',name+'.txt',name+'_mid.txt']
    if k!=8:
        fn=name+'_start.txt'
        wide(k,*({3:(13,13),6:(8,11)}[k]),fn)
        args.append(fn)
    assert not any(Path(z).exists() for z in args[5:7])
    with open(name+'.csv','x') as f:subprocess.run(args,stdout=f,check=True)
    print('completed',k,flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as ex:list(ex.map(job,[3,6,8]))
    from verify import verify
    from winding import lengths
    from statistics import mean
    with open('matched_results.csv','x',newline='') as dest:
        wr=None
        for k in (3,6,8):
            for mode in ('small','spread'):
                base=f'match{k}' if ((k==8)==(mode=='small')) else fname(2048,k if k!=8 else 0,0)
                a=list(csv.DictReader(open(base+'.csv')))[-50:]
                z={'period':k,'start':mode,'base':base,**{q:mean(float(x[q]) for x in a) for q in ['N4','share','density','distance']}}
                for suffix in ['_mid','']:
                    p=Path(base+suffix+'.txt')
                    assert verify(p)['causal']
                    h=lengths(p)
                    for field in ('shortest','timelike_loop'):z[field+suffix]=h[field]
                if not wr:wr=csv.DictWriter(dest,fieldnames=z);wr.writeheader()
                wr.writerow(z);print(z,flush=True)
