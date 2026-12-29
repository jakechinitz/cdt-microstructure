def improve(s,p,version):
 def rep(old,new):
  nonlocal s
  assert s.count(old)==1,(old,s.count(old))
  s=s.replace(old,new)
 if p.name=='longk.c':
  rep('static int block(int v,int u,int sign){','static int block(int v,int u,int sign,int picked){')
  rep('int b=a?0:sign;', '''int b=a?0:sign;
 // A zero spoke may be turned on only if it agrees with the
 // unchanged signs in the opposite tetrahedron of the selected simplex.
 if(!a){
   unsigned P=parts(picked),vx=1u<<where_in(C[picked],v),ux=1u<<where_in(C[picked],u);
   unsigned lo=P&31,hi=P>>5;
   if((lo&~vx)&&(hi&~vx)){
     if(!((sign==1?hi:lo)&ux))return 0;
   }else if(!((sign==1?lo:hi)&vx))return 0;
 }''')
  rep('int *p=C[alive[RI(N4)]],q[5];','int picked=alive[RI(N4)],*p=C[picked],q[5];')
  rep('block(q[0],q[1],RI(2)?1:-1)','block(q[0],q[1],RI(2)?1:-1,picked)')
 if p.name=='scan_kernel.h':
  rep('static int cone(const int*f,int k){', '''// Each opposite face is one clique per colour. An all-spatial
// face can meet just one non-neutral side of a signed simplex.
static int small_link(const int *f,int k){
 int cnt[3]={0},cr=0,j=0;
 for(int i=1;i<k;i++)if(sn[f[i]]<sn[f[j]])j=i;
 int x=f[j],y=f[(j+1)%k],z=k==3?f[(j+2)%3]:-1;
 if(++stp==0){memset(lst,0,sizeof lst);stp=1;}
 for(int i=0;i<sn[x];i++){
   int c=st[x][i];const int *p=C[c];
   if(!local_has(c,y)||(k==3&&!local_has(c,z)))continue;
   unsigned skip=(1u<<where_in(p,x))|(1u<<where_in(p,y));
   if(k==3)skip|=1u<<where_in(p,z);
   unsigned b=parts(c),lo=b&31,hi=b>>5;
   unsigned coloured=(skip&lo)?hi:(skip&hi)?lo:0;
   int dir=(skip&lo)?2:0;
   cr+=k==3&&__builtin_popcount(coloured)==1;
   int first[3]={-1,-1,-1};
   for(unsigned r=31^skip;r;r&=r-1){
     int j=__builtin_ctz(r),v=p[j],q=(coloured>>j)&1?dir:1;
     if(lst[v]!=stp){lst[v]=stp;uf[v]=v;cnt[q]++;}
     if(first[q]==-1)first[q]=v;
     else{int a=fd(first[q]),d=fd(v);if(a!=d){uf[a]=d;cnt[q]--;}}
   }
 }
 return cnt[0]==1&&cnt[2]==1&&(k==3?cr==4:cnt[1]==1);
}
static int cone(const int*f,int k){
 if(!np&&k>1){
   int a=small_link(f,k);
#ifdef VERIFY_LOCAL
   assert(a==cone_original(f,k));
#endif
   return a;
 }''')
  rep('static int hook=0;', 'static int certified=0;static int hook=0;')
  rep('ok=touched(A,no+nn_);','''if(!certified)ok=touched(A,no+nn_);
#ifdef VERIFY_LOCAL
 else assert(touched(A,no+nn_));
#endif
 ''')
 if p.name in ('spatial.h','moveK.h'):
  rep('int ok=doit(1.);np=0;', 'certified=1;int ok=doit(1.);certified=0;np=0;')
 if 'audit' in version and p.name=='longk.c':
  s='#define VERIFY_LOCAL 1\n'+s
 return s
