"""Independent candidates for the qualified D build. Preserve random draws and local cutoffs."""
from build30 import compile_tree
from build import here,sys
def change(name,s,version):
 def rep(a,b,n=1):
  nonlocal s
  assert s.count(a)==n,(a,s.count(a))
  s=s.replace(a,b)
 if version in ('wide','both','proof') and name=='scan_kernel.h':
  a=s.index('static int link_vertex(')
  b=s.index('// Each opposite face',a)
  wide=s[a:b].replace('link_vertex(','link_large(').replace('u64 ','U128 ').replace('[64]','[128]').replace('z==64','z==128').replace('1ULL<<','(U128)1<<').replace('__builtin_popcountll','pop128').replace('__builtin_ctzll','low128')
  s=s[:b]+'''typedef unsigned __int128 U128;
static inline int pop128(U128 x){return __builtin_popcountll((u64)x)+__builtin_popcountll((u64)(x>>64));}
static inline int low128(U128 x){return (u64)x?__builtin_ctzll((u64)x):64+__builtin_ctzll((u64)(x>>64));}
'''+wide+s[b:]
  rep('int z=link_vertex(f[0]);','''int z;
 if(sn[f[0]]>=640)z=link_large(f[0]);
 else {z=link_vertex(f[0]);if(z<0)z=link_large(f[0]);}''')
  if version=='proof':
   rep('if(z<0)return cone_original(f,k);','if(z<0)return cone_original(f,k); if(sn[f[0]]>=220)assert(z==cone_original(f,k));')
 if version in ('memo','both','proof'):
  if name=='scan_kernel.h':
   rep('static void addc(const int*v){','''static u64 revision[MV];
static inline void invalidate(int c){
 groups[c]=0;
 for(int j=0;j<5;j++)revision[C[c][j]]++;
}
static void addc(const int*v){''')
   rep('int x=v[i];if(sn[x]==sc[x])','int x=v[i];revision[x]++;if(sn[x]==sc[x])')
   rep('int x=v[i],p=spos[c][i]','int x=v[i];revision[x]++;int p=spos[c][i]')
   rep('groups[o[z]]=0;', 'invalidate(o[z]);',2)
  if name=='longk.c':
   rep('groups[st[v][z]]=0;', 'invalidate(st[v][z]);',2)
  if name=='batch.h':
   rep('a->w+=y<z?-p.lift:p.lift;','a->w+=y<z?-p.lift:p.lift;revision[y]++;revision[z]++;')
   rep('static int choices(int s,Operation *inverse){','''// Split feasibility depends on the labelled star of x and on nonlayer.
// For joins we require both endpoint stars to be unchanged.
// A free label on a split has no incidences. Always use the current free id.
typedef struct {u64 rx,ry;int y,yes;} Cached;
static Cached known[MV][2][2];
static int choices(int s,Operation *inverse){''')
   rep('if(s&&!nv)return 0;', 'if(s&&!nv)return 0;')
   rep('''int y=s?vfre[nv-1]:only(x,h);
        if(y<0)continue;
        reset_();
        if(s?plan_splitC(x,y,h):plan_joinC(x,y,h)){''','''if(s&&!nonlayer(total))continue;
        Cached *r=&known[x][s][h>0];
        int y=s?vfre[nv-1]:(r->rx==revision[x]?r->y:only(x,h));
        if(r->rx!=revision[x]||(!s&&y>=0&&r->ry!=revision[y])){
          reset_();
          int ok=y>=0&&(s?plan_splitC(x,y,h):plan_joinC(x,y,h));
          *r=(Cached){revision[x],s||y<0?0:revision[y],y,ok};
        }
#ifdef VERIFY_CACHE
        if(!s)assert(y==only(x,h));
        reset_();assert(r->yes==(y>=0&&(s?plan_splitC(x,y,h):plan_joinC(x,y,h))));
#endif
        if(r->yes){''')
   rep('f[j]=choices(s,NULL);','''// The preceding inverse list remains in pool until the next mutation.
    if(j&&s!=(first^(size==4?(j-1)/2:((j-1)%2))))f[j]=b[j-1];
    else f[j]=choices(s,NULL);''')
   if version=='proof':s='#define VERIFY_CACHE 1\n'+s
 return s
def build(k,e):compile_tree(here/(e+str(k)),here/('fast'+str(k)),lambda name,s:change(name,s,e))
if __name__=='__main__':
 for e in sys.argv[2:]:build(int(sys.argv[1]),e)
