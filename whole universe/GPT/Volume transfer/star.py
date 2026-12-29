from launch_t import *
def compileS(zig):
    a=Path('bench.h').read_text().replace('k++)transferT(mode==-1);','k++)transferS(mode==-1);')
    b=Path('transfer.h').read_text().replace('#include "bench.h"','#include "spatial.h"\n#include "benchS.h"')
    put('benchS.h',a);put('moveS.h',b);put('star.c',Path('transfer.c').read_text().replace('transfer.h','moveS.h'))
    subprocess.run([zig,'cc','-O3','-march=native','star.c','-o','star.exe'],check=True)
def launch(job):
    i,tag,mode,count,reps,seed=job
    name=names[i]+'_'+tag
    args=['./star.exe',name,base/(names[i]+'_on_3000'),seed+i,count,reps,mode]
    with open(name+'.csv','x') as out,open(name+'.log','x') as err:
        subprocess.run(list(map(str,args)),stdout=out,stderr=err,check=True)
    a=[r for r in csv.reader(open(name+'.csv')) if r[0]=='M']
    print(name,round(sum(float(x[4]) for x in a),3),[sum(int(t[j]) for t in a) for j in range(10,18)],flush=True)
if __name__=='__main__':
    if 'test' in sys.argv:compileS(sys.argv[1])
    for tag in ['test','calS','shortS','longS']:
        if tag in sys.argv:
            mode,count,reps,seed={'test':(-1,1,4000,285110),'calS':(1,2,25000,285120),'shortS':(1,32,20000,285130),'longS':(1,32,200000,285140)}[tag]
            with ThreadPoolExecutor(2) as ex:list(ex.map(launch,[(i,tag,mode,count,reps,seed) for i in range(4)]))
