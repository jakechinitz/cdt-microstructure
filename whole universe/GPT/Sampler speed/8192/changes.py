def alter(s,p,version):
 def rep(old,new):
  nonlocal s
  assert s.count(old)==1,(old,s.count(old))
  s=s.replace(old,new)
 def cut(a,b,new):
  nonlocal s
  i=s.index(a);j=s.index(b,i+1)
  s=s[:i]+new+s[j:]
 if p.name=='scan_kernel.h':
  rep('static int C[MC][5]', 'static int across[MC][5];\nstatic int C[MC][5]')
  rep('H*h=ins(key(a,k));', '''H*h=ins(key(a,k));
 if(k==4){
    int side=29-m;
    if(h->c==1){across[c][side]=h->x;across[h->x][h->l]=c;}
    h->l^=side;h->w=c;
 }''')
  rep('H*h=fnd(key(a,k));h->x^=c;', 'H*h=fnd(key(a,k));if(k==4)h->l^=29-m;h->x^=c;')
  rep('int j=0;\n for(int i=1;i<k;i++)if(sn[f[i]]', '''if(k==5){
    H*h=fnd(key(f,4));if(!h)return 0;
    if(h->c==2){int x=h->w,y=h->x^x;
      if(local_has(x,f[4])){o[0]=x;return 1;}
      if(local_has(y,f[4])){o[0]=y;return 1;}
      return 0;}
 }
 int j=0;
 for(int i=1;i<k;i++)if(sn[f[i]]''')
  rep('int c=-1;for(int z=0;z<sn[a[0]];z++){int x=st[a[0]][z];if(local_has(x,a[1])&&local_has(x,a[2])&&local_has(x,a[3])){c=x;break;}}','int c=h->w;')
  rep('int f=fnd(key(w,4))->x^c;', 'int f=across[c][j];')
  rep('int n=star(p,2,o,4);if(n!=4)', 'if(fnd(key(p,2))->c!=4)return 0;int n=star(p,2,o,4);if(n!=4)')
  rep('int n=star(p,3,o,3);if(n!=3)', 'if(fnd(key(p,3))->c!=3)return 0;int n=star(p,3,o,3);if(n!=3)')
  rep('int n=star(p,2,o,60);','if(fnd(key(p,2))->c>60)return 0;int n=star(p,2,o,60);')
  cut('  int c=st[x][i],w[4]={x};',' if(nt<4||N4+nt>MC)', '''  int c=st[x][i];if(sgn[i]>0)continue;
  int *p=C[c];unsigned b=parts(c),k=where_in(p,x),v=1u<<k;
  for(int j=0;j<5;j++)if(j!=k){
    int f=across[c][j];if(sgn[fid[f]]<0)continue;
    unsigned face=31^(1u<<j);
    if((b&face)&&((b>>5)&face))return 0;
    if(n+nt>=CAP)return 0;
    int r=0;for(unsigned q=face^v;q;q&=q-1)cut[nt][r++]=p[__builtin_ctz(q)];
    nt++;
  }
 }
''')
  rep(' legalcoin[1]++;',''' legalcoin[1]++;
 for(int i=0;i<n;i++){
  int c=st[x][i];memcpy(old_[no++],C[c],20);
  unsigned sb=parts(c),bit=1u<<where_in(C[c],x);
  unsigned negmask=bit&(sb>>5)?sb&31:0,posmask=bit&sb?sb>>5:0;
  for(int j=0;j<5;j++){
   int u=C[c][j];nw[nn_][j]=u==x&&sgn[i]>0?y:u;
   if(u==x)continue;
   int t=((int)(posmask>>j)&1)-((int)(negmask>>j)&1);
   assert(remember(u,t,sgn[i]<0?1:2));
  }nn_++;
 }''')
 if p.name=='bridge.h':
  rep('H *g=fnd(key(f,4));if(!g||g->c!=2)return 0;\n      if(sgn[fid[g->x^c]]<0)continue;', 'if(sgn[fid[across[c][j]]]<0)continue;')
 if p.name=='moveK.h':
  rep('H*h=fnd(key(p->f,4));assert(h&&h->c==2);\n int a=h->x^c,','int a=across[c][skip],')
 if p.name=='spatial.h':
  rep('int j=fnd(key(p->f,4))->x^c;', 'int j=across[c][k];')
 if p.name=='longk.c':
  cut(' int g[5];D=sizeB=0;', ' for(int i=0;i<nz;i++){int q=', ''' D=sizeB=0;
 for(int i=0;i<n;i++){
  int c=st[v][i],*p=C[c];unsigned used=0;
  for(int j=0;j<5;j++)if(p[j]!=v){
   int x=p[j];while(parent[x]!=x){parent[x]=parent[parent[x]];x=parent[x];}
   if(x==root){
    used|=1u<<j;if(stamp[p[j]]==gen){stamp[p[j]]=0;setp(v,p[j],b);}
   }
  }
  if(!used)continue;
  unsigned old=parts(c),bit=1u<<where_in(p,v),lo=old&31,hi=old>>5;
  unsigned plus=(lo&bit)?hi:0,minus=(hi&bit)?lo:0;
  if(used&~(a==1?plus:a==-1?minus:31^(plus|minus)))return 0;
  plus=(plus&~used)|(b==1?used:0);minus=(minus&~used)|(b==-1?used:0);
  if(plus&&minus)return 0;
  D-=(lo|hi)!=31;
  lo&=~bit;hi&=~bit;
  if(lo&&hi){
    if((plus&&plus!=hi)||(minus&&minus!=lo))return 0;
    D+=((lo|hi|((plus|minus)?bit:0))!=31);
  }else{
    if(!(plus|minus))return 0;
    D+=((plus|minus|bit)!=31);
  }
  memcpy(B[sizeB++],p,20);
 }
 if(!np||!sizeB)return 0;
 int nz=np;np=0;before(B,sizeB);
''')
 return s
