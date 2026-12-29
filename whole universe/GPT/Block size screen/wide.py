from make_scan import swap,write,Path,sys,subprocess
from runs import ThreadPoolExecutor
def build(zig):
    k=Path('../Local time trades/k_guard.c').read_text().replace('#include "','#include "../Local time trades/')
    k=swap(k,'#define CAP 240','#define CAP 1024')
    k=swap(k,'#define ROLLBACK_EDGES 2400','#define ROLLBACK_EDGES 11000')
    k=k.replace('[400][5]','[1024][5]').replace('cs[400]','cs[1024]').replace('[800][5]','[2048][5]')
    k=swap(k,'static long long splitn,mergen,','static long long overB,overT,overBA,overTA;\nstatic long long splitn,mergen,')
    k=swap(k,'int accepted=split?(nv', 'if(sn[x]>=240)overT++;int accepted=split?(nv')
    k=swap(k,'reset_();return accepted;', 'if(accepted&&(no>240||nn_>240))overTA++;reset_();return accepted;') if 'reset_();return accepted;' in k else swap(k,'np=0;return accepted;\n}\n\n#include', 'if(accepted&&(no>240||nn_>240))overTA++;np=0;return accepted;\n}\n\n#include')
    write('wide_kernel.h',k)
    mix=Path('../Local mixing/mix.c').read_text()
    head=Path('../Local mixing/monitor_head.h').read_text().replace('../Local time trades/k_guard.c','wide_kernel.h')
    mix=swap(mix,'#include "monitor_head.h"',head)
    mix=swap(mix,'static int B[400][5]','static int B[1024][5]')
    mix=swap(mix,'if(!n||n>400)return 0;', 'if(n>400)overB++;if(!n||n>1024)return 0;')
    mix=swap(mix,'stats_(2);return 1;', 'if(n>400)overBA++;stats_(2);return 1;')
    w=swap(Path('timed.c').read_text(),'#include "../Local mixing/mix.c"',mix)
    w=swap(w,'if(save)save2(argv[7],i);','if(save)save2(argv[7],i);fprintf(stderr,"extra,%lld,%lld,%lld,%lld\\n",overB,overBA,overT,overTA);')
    write('wide.c',w)
    subprocess.run([zig,'cc','-O3','-march=native','wide.c','-o','wide.exe'],check=True)
def replay(k):
    s=['thin','spread'][k]
    first=int(Path('u2048_'+s+'.times').read_text().splitlines()[-1].split(',')[0])
    last=int(Path('carry_'+s+'.times').read_text().splitlines()[-1].split(',')[0])
    for tag,init,rng,sz,p in [('wide','none',734741+17*2048+107*k,first,7*k),('follow',f'wide_{s}_{first}',538001+113*k,last,-1)]:
        root=f'{tag}_{s}'
        with open(root+'.csv','x') as out,open(root+'.times','x') as err:
            cmd=['./wide.exe',2048,p,rng,-sz,6,10,root,1,init]
            subprocess.run(list(map(str,cmd)),stdout=out,stderr=err,check=True)
        print(root,Path(root+'.times').read_text().splitlines()[-1],flush=True)
if __name__=='__main__':
    build(sys.argv[1])
    with ThreadPoolExecutor(2) as ex:list(ex.map(replay,[0,1]))
