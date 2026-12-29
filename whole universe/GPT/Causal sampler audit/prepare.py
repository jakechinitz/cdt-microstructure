from pathlib import Path
import difflib
src=Path("u_received.c").read_text()
fix=src
def change(a,b):
    global fix
    assert fix.count(a)==1,a
    fix=fix.replace(a,b)
change('static int pe[64][3],np;', '''// With n<=40, the largest moved patch is a k=3 star after splitting:
 // 6+5n<=206 distinct edges. The k=2 bound is 8+3n<=128. See AUDIT.md.
 #define ROLLBACK_EDGES 256
 static int pe[ROLLBACK_EDGES][3],np;''')
change('int oe[64][3]','int oe[ROLLBACK_EDGES][3]')
change('noe<64','noe<ROLLBACK_EDGES')
change('static int sv[64][3];int nsv=np;memcpy(sv,pe,sizeof(int)*3*np);','')
change('(void)sv;(void)nsv;','')
change('static int step(){','static int propose_step(){')
change('static void init(){','static int step(void){int accepted=propose_step();np=0;return accepted;}\nstatic void init(){')
change('static int doit(double acc){int g[5];','static int doit(double acc){if(N4+nn_-no>MC)return 0;int g[5];')
# Signed stamp rollover would otherwise be undefined on long runs.
change('static int lst[MV],lidx[MV],col[MV],uf[MV],stp=0;', 'static int col[MV],uf[MV];static unsigned int lst[MV],stp=0;')
change('static int*es_,estp=0;', 'static unsigned int*es_,estp=0;')
change('stp++;int nl=0,cr=0,cnt[3]={0};estp++;','if(++stp==0){memset(lst,0,sizeof lst);stp=1;}int nl=0,cr=0,cnt[3]={0};if(++estp==0){memset(es_,0,(1<<20)*sizeof(*es_));estp=1;}')
for name,data in [('u_checked.c',fix),('repair.diff',''.join(difflib.unified_diff(src.splitlines(True),fix.splitlines(True),'u.c','u_checked.c')))]:
    with open(name,'x') as f:f.write(data)
# Test copies only. Redirect calls from step() to a fixture domain predicate.
for name,base in [('original',src),('fixed',fix)]:
    with open('hook_'+name+'.c','x') as f:
        f.write(base.replace('static int cmpc[8];','static int test_accept(double);\n#define doit test_accept\nstatic int cmpc[8];').replace('static void init(){','#undef doit\nstatic void init(){'))
