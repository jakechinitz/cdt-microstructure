from launch import *
def put(f,s):
    p=Path(f)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
def build(zig):
    a=Path('bridge.c').read_text().replace('#include "scan_kernel.h"','static int slack;\n#include "diagnose_kernel.h"').replace('argc==15','argc==16);slack=atoi(argv[15]);assert(slack==0||slack==1').replace('#include "bridge.h"','#include "diagnose_bridge.h"').replace('fclose(tr);','fprintf(stderr,"cuts,%ld,%ld,%ld,%ld\\n",shortC[0],shortC[1],longC[0],longC[1]);fclose(tr);')
    b=Path('bridge.h').read_text().replace('static int contactC','static long shortC[2],longC[2];\nstatic int contactC').replace('int ok=doit(1.);','long oldum=um,oldub=ub;int ok=doit(1.);shortC[split]+=um-oldum;longC[split]+=ub-oldub;')
    k=Path('scan_kernel.h').read_text().replace('../Local time trades/fixed_guard.h','diagnose_guard.h')
    g=Path('../Local time trades/fixed_guard.h').read_text().replace('walk_bound(x,FIX-1,0)','walk_bound(x,FIX-1-slack,0)')
    assert 'FIX-1-slack' in g and 'oldum' in b
    for p,s in [('diagnose.c',a),('diagnose_bridge.h',b),('diagnose_kernel.h',k),('diagnose_guard.h',g)]:put(p,s)
    subprocess.run([zig,'cc','-O3','-march=native','diagnose.c','-o','diagnose.exe'],check=True)
def trial(i,w):
    name=f'd{i}w{w}_on'
    cmd=['./diagnose.exe',1024,-1,460122+i,-1500,6,10,name,1,old/'witness0_0',1,1,.02,1,2,w]
    with open(name+'.csv','x') as f,open(name+'.times','x') as err:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=err,check=True)
    if not w:
        for ext in ['.bin','.geom','.csv','.events']:assert Path(f'm{i}_plain_on'+ext).read_bytes().startswith(Path(name+ext).read_bytes())
    print(name,Path(name+'.times').read_text().splitlines()[-4:],flush=True)
if __name__=='__main__':
    build(sys.argv[1])
    with ThreadPoolExecutor(3) as ex:list(ex.map(lambda p:trial(*p),[(0,0),(1,0),(0,1),(1,1)]))
