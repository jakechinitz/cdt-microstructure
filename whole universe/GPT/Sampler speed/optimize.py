from pathlib import Path
def convert(name,s):
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,a
  s=s.replace(a,b)
 def cut(a,b,new):
  nonlocal s
  l=s.index(a);r=s.index(b,l+len(a))
  s=s[:l]+new+'\n'+s[r:]
 if name=='scan_kernel.h':
  cut('static u64 key(', '// labels:',Path('keys.h').read_text())
  rep('static int cone(', 'static int cone_original(')
  rep('static long why[8];',Path('link.h').read_text()+'\nstatic long why[8];')
  # Fixed lists in the same order as ascending subset masks.
  from itertools import combinations
  masks=sorted([list(t) for k in range(1,5) for t in combinations(range(5),k)],key=lambda t:(len(t),sum(1<<i for i in t)))
  tab='static const int subface[30][4]={'+','.join('{'+','.join(map(str,t))+'}' for t in masks)+'};\nstatic const int beginface[]={0,0,5,15,25,30};\n'
  rep('static void addc(',tab+'static void addc(')
  rep('for(int m=1;m<32;m++){if(__builtin_popcount(m)!=k)continue;int a[4],n=0;for(int j=0;j<5;j++)if(m>>j&1)a[n++]=A[i][j];','''for(int m=beginface[k];m<beginface[k+1];m++){
   const int*t=subface[m];int *p=A[i];int a[4]={p[t[0]],p[t[1]],p[t[2]],p[t[3]]};''')
  s=s.replace('for(int m=1;m<32;m++){int k=__builtin_popcount(m);if(k<2||k>4)continue;int a[4],n=0;for(int i=0;i<5;i++)if(m>>i&1)a[n++]=v[i];','for(int k=2;k<=4;k++)for(int m=beginface[k];m<beginface[k+1];m++){const int*t=subface[m];int a[4]={v[t[0]],v[t[1]],v[t[2]],v[t[3]]};')
  rep('int t=raw(x,u);\n   if(!remember(u,t,sgn[i]', 'unsigned sb=parts(c);int t=sgn[i]>0?((sb>>(5+j))&1):-((int)(sb>>j)&1);\n   if(!remember(u,t,sgn[i]')
  # A neutral cell takes an arbitrary split side; in that case all its spokes are zero.
  rep('int t=sgn[i]>0?((sb>>(5+j))&1):-((int)(sb>>j)&1);', 'int t=!ns||side_cached(c,x)?(sgn[i]>0?(int)((sb>>(5+j))&1):-((int)(sb>>j)&1)):0;')
  rep('#define HB 22','#define HB 18\nstatic unsigned short groups[MC];')
  rep('int c=fre[--nfre];memcpy','int c=fre[--nfre];groups[c]=0;memcpy')
  rep('alive[N4++]=c;', 'assert(N4<10000);alive[N4++]=c;')
  cut('static int star(', '// signs in a piece',Path('fast.h').read_text())
  rep('static u64 seen[4096];int ns=0;', 'static MemoKey seen[8192];static unsigned gen;if(++gen==0){memset(seen,0,sizeof seen);gen=1;}')
  rep('int dup=0;for(int z=0;z<ns&&!dup;z++)dup=seen[z]==q;if(dup)continue;if(ns<4096)seen[ns++]=q;', 'if(seen_here(seen,gen,q))continue;')
  rep('int c=-1;for(int z=0;z<sn[a[0]];z++){int x=st[a[0]][z];if(has(x,a[1])&&has(x,a[2])&&has(x,a[3])){c=x;break;}}if(!okw(a,c))', '''if(d(a[0],a[1])||d(a[0],a[2])||d(a[0],a[3])||d(a[1],a[2])||d(a[1],a[3])||d(a[2],a[3]))continue;
   int c=-1;for(int z=0;z<sn[a[0]];z++){int x=st[a[0]][z];if(local_has(x,a[1])&&local_has(x,a[2])&&local_has(x,a[3])){c=x;break;}}if(!okw(a,c))''')
  rep('int oe[ROLLBACK_EDGES]','int ids_old[1024];int oe[ROLLBACK_EDGES]')
  rep('if(n!=1){printf("old piece','ids_old[i]=cs[0];if(n!=1){printf("old piece')
  rep('star(old_[i],5,cs,4);delc(cs[0]);','delc(ids_old[i]);')
  rep('h->l=p[0]<p[1]?l2:-l2;', 'h->l=p[0]<p[1]?l2:-l2;for(int z=0;z<n;z++)groups[o[z]]=0;')
  rep('h->l=sv;return 0;', 'h->l=sv;for(int z=0;z<n;z++)groups[o[z]]=0;return 0;')
  rep('for(int j=0;j<5&&!l;j++)if(C[c][j]!=x)l=raw(x,C[c][j]);','l=side_cached(c,x);')
 if name=='bridge.h':
  cut('static int sideC(', '// Validate the common', 'static int sideC(int c,int x,int h){return h*side_cached(c,x);}')
 if name=='longk.c':
  cut(' for(int i=0;i<n;i++){\n  int *p=C[st[v][i]],t[4]', ' int root=u;',Path('block.h').read_text())
  rep('if(touched(B,sizeB)', 'for(int z=0;z<n;z++)groups[st[v][z]]=0;\n if(touched(B,sizeB)')
  rep('fnd(key(pe[i],2))->l=v<q?a:-a;}','fnd(key(pe[i],2))->l=v<q?a:-a;}for(int z=0;z<n;z++)groups[st[v][z]]=0;')
 return s
