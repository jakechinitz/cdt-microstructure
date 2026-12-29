from pathlib import Path
import math,csv,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
base=Path('../Free shortest loop')
src=Path('../Contact bridge')
sys.path.append(str(base))
from loop import names,starts
def put(p,s):
    p=Path(p)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
def build(zig):
    for f in ['angle.dat','length.h','start.h']:put(f,(base/f).read_text())
    a=(base/'loop.c').read_text().replace('int main(int argc','#include "batch.h"\nint main(int argc').replace('assert(argc==16);','assert(argc==17);int mode=atoi(argv[16]);testing=(mode<0);assert(!atoi(argv[15]));')
    a=a.replace(' int i=0;clock_t start=', ''' sprintf(fn,"%s.batch",argv[7]);batches=fopen(fn,"wx");assert(batches);
 fprintf(batches,"sw,size,first,done,n0,m0,n1,m1,old,new,diff,z,q,take,test,f0,b0,f1,b1,f2,b2,f3,b3\\n");
 int i=0;clock_t start=''').replace('   i++;\n  }\n  measure2','   i++;if(mode&&!(i%2))batch(i);\n  }\n  measure2').replace('fclose(lengthFile);','fclose(batches);fclose(lengthFile);')
    assert 'batch(i)' in a
    put('group.c',a)
    subprocess.run([zig,'cc','-O3','-march=native','group.c','-o','group.exe'],check=True)
def odds(name):
    t=list(csv.DictReader(open(name+'.batch')))
    for r in t:
        k,j,first=map(int,[r['size'],r['done'],r['first']])
        n,m,v,w=[int(r[z]) for z in ['n0','m0','n1','m1']]
        assert v-n==sum(2*(first^(i//2 if k==4 else i%2))-1 for i in range(j))
        if j<k:assert not int(r['take'])
        delta=(v-n)*math.log(4.)-.8*(w-m)-.02*((w-1024)**2-(m-1024)**2)
        a=-sum(math.log(int(r[f'f{i}'])) for i in range(j))
        b=-sum(math.log(int(r[f'b{i}'])) for i in reversed(range(j)))
        assert abs(delta-float(r['z']))<1.e-10 and abs(b-a-float(r['q']))<1.e-10
        assert abs(a+min(0.,delta+b-a)-(delta+b+min(0.,a-b-delta)))<1.e-10
    return t
def run(i,name,sw,mode):
    cmd=['./group.exe',1024,-1,706331+i,-sw,6,10,name,1,src/starts[i],1,1,.02,1,2,0,mode]
    with open(name+'.csv','x') as f,open(name+'.times','x') as e:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=e,check=True)
    rows=odds(name);taken=[r for r in rows if r['take']=='1' and r['diff']=='1']
    print(name,len(rows),sum(t['size']==t['done'] for t in rows),len(taken),[sum(r['size']==str(j) for r in taken) for j in [2,3,4]],Path(name+'.times').read_text().splitlines()[-3],flush=True)
    if not mode:
        for ext in ['.bin','.geom','.csv','.lengths','.events']:
            assert (base/(names[i]+ext)).read_bytes().startswith(Path(name+ext).read_bytes())
    return len(taken)
def pre():
    run(0,'disabled2',100,0)
    assert sum(run(i,'proof'+str(i),300,-1) for i in [0,2])>0
if __name__=='__main__':
    if 'test' in sys.argv:build(sys.argv[1]);pre()
    if 'main' in sys.argv:
        with ThreadPoolExecutor(3) as ex:list(ex.map(lambda i:run(i,names[i],6000,1),[0,2,1,3]))
