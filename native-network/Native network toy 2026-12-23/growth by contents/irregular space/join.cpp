#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <ctime>
#include <cstdint>
using namespace std;typedef unsigned char u8;
static int L,n0;static int P[12][4],PI[12][4];static vector<int> G3[4][4];
// cells: id. kind 0 = A, 1 = B. face = cell*4+port. end = cell*64+r*16+o*4+l
static const int MC=2600;static int kind_[MC],nbr[MC][4],gp[MC][4];static bool gone[MC],openf[MC*4];static int mate[MC*64],clen[MC*64];
static inline int E(int c,int r,int o,int l){return c*64+r*16+o*4+l;}
static int cost=0,Cmax,ncell;static int left_[2];static long nodes=0,sols=0;static double tlim;static clock_t t0;static vector<int> OF;static bool timeout_=false;
static inline int f(int l){return (l-6)*(l-6)/4;}static inline int f_(int l){return (l-6)*(l-6)/4;}static inline int lb(int l){return l<=6?0:f((l+1)/2*2);}
struct U{int*p;int v;};static vector<U> st;static inline void set(int*p,int v){st.push_back({p,*p});*p=v;}static void undo(size_t k){while(st.size()>k){*st.back().p=st.back().v;st.pop_back();}}
static int olb=0; // sum of lb over open chains
static bool join(int a,int r,int b,int g){ // a is A
  int q=P[g][r];for(int i=0;i<4;i++){if(nbr[a][i]==b)return false;}
  for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||o==l)continue;int x=E(a,r,o,l),y=E(b,q,P[g][l],P[g][o]);
    if(mate[x]==y){int c=clen[x];if(c<4||(c&1))return false;set(&cost,cost+f(c));set(&olb,olb-lb(c));}
    else{int mx=mate[x],my=mate[y],c=clen[x]+clen[y];set(&olb,olb-lb(clen[x])-lb(clen[y])+lb(c));set(&mate[mx],my);set(&mate[my],mx);set(&clen[mx],c);set(&clen[my],c);}
    if(cost+olb>Cmax)return false;}
  set(&nbr[a][r],b);set(&gp[a][r],g);set(&nbr[b][q],a);return true;}
static void newcell(int c,int k){kind_[c]=k;for(int r=0;r<4;r++){nbr[c][r]=-1;for(int o=0;o<4;o++)for(int l=0;l<4;l++)if(o!=r&&l!=r&&o!=l){mate[E(c,r,o,l)]=E(c,o,r,l);clen[E(c,r,o,l)]=1;}}}
static char outp[200];static int d_;static long maxs=6;
static long torn_=0,pinch_=0;static int X6=0;
static int uf[MC*10];static int fnd(int a){while(uf[a]!=a){uf[a]=uf[uf[a]];a=uf[a];}return a;}
static const int MM[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
static int legal(){for(int i=0;i<ncell*10;i++)uf[i]=i;int nc=0;for(int a=0;a<ncell;a++)if(!gone[a]){nc++;if(!kind_[a])for(int r=0;r<4;r++){int*G=P[gp[a][r]],b=nbr[a][r],q=G[r];for(int i=0;i<4;i++)if(i!=r){uf[fnd(10*a+i)]=fnd(10*b+MM[q][G[i]]);uf[fnd(10*a+MM[r][i])]=fnd(10*b+G[i]);}}}
  int V=0;for(int a=0;a<ncell;a++)if(!gone[a])for(int i=0;i<10;i++)V+=fnd(10*a+i)==10*a+i;
  // loops from scratch
  static int seen[MC*64];static int sv=0;sv++;int E2=0;for(int c=0;c<ncell;c++)if(!gone[c])for(int r=0;r<4;r++)for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||o==l)continue;int cc=c,a=r,b=o,e=l;if(seen[E(cc,a,b,e)]==sv)continue;E2++;
     do{seen[E(cc,a,b,e)]=sv;int nx=nbr[cc][b],na,nb,ne;if(!kind_[cc]){int*G=P[gp[cc][b]];na=G[b];nb=G[e];ne=G[a];}else{int*G=0;int A=nx;int rr=-1;for(int i=0;i<4;i++)if(nbr[A][i]==cc)rr=i;G=PI[gp[A][rr]];na=G[b];nb=G[e];ne=G[a];}cc=nx;a=na;b=nb;e=ne;}while(!(cc==c&&a==r&&b==o&&e==l));}
  int Ed=E2/2;X6=Ed-2*nc;if(V!=Ed-nc){torn_++;return 0;}for(int a=0;a<ncell;a++)if(!gone[a])for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)if(fnd(10*a+i)==fnd(10*a+j)){pinch_++;return 0;}return 1;}
static int Xold,hd[4001];static bool want0;static void emit(){if(!legal())return;sols++;int dx=X6-Xold;if(dx<-2000)dx=-2000;hd[dx+2000]++;if(dx==0&&want0)timeout_=true;return;int bend=0;
  if(sols>maxs)return;char fn[260];sprintf(fn,"%s_%ld",outp,sols);FILE*h=fopen(fn,"w");static int id[MC];int ia=0,ib=0;for(int c=0;c<ncell;c++)if(!gone[c])id[c]=kind_[c]?ib++:ia++;fprintf(h,"%d\n",ia);
  for(int c=0;c<ncell;c++)if(!gone[c]&&!kind_[c])for(int r=0;r<4;r++){int*G=P[gp[c][r]];fprintf(h,"%d %d %d %d %d %d %d\n",id[c],r,id[nbr[c][r]],G[0],G[1],G[2],G[3]);}fclose(h);
  printf("  found %s score %d extra loops %d\n",fn,cost,X6);fflush(stdout);}
static void rec(){nodes++;if((nodes&4095)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlim)timeout_=true;if(timeout_)return;
  // open faces
  static thread_local int dummy;vector<int> F[2];for(int x:OF){int c=x/4;if(nbr[c][x%4]<0)F[kind_[c]].push_back(x);}
  if(F[0].empty()&&F[1].empty()){if(left_[0]==0&&left_[1]==0)emit();return;}
  if(F[0].size()+F[1].size()==0)return;
  int best=1<<30,bx=-1;vector<pair<int,int>> bo;
  for(int k=0;k<2;k++)for(int x:F[k]){int c=x/4,r=x%4;vector<pair<int,int>> o;
     for(int y:F[1-k]){int c2=y/4,r2=y%4;int a=k?c2:c,ar=k?r2:r,b=k?c:c2,br=k?r:r2;for(int g:G3[ar][br]){size_t s=st.size();if(join(a,ar,b,g))o.push_back({y,g});undo(s);if((int)o.size()>=best)break;}if((int)o.size()>=best)break;}
     if((int)o.size()<best&&left_[1-k]>0){ // new cell: one way up to its own symmetry
        int nc=ncell;newcell(nc,1-k);size_t s=st.size();int a=k?nc:c,b=k?c:nc;int ar=k?0:r,br=k?r:0;int g=G3[ar][br][0];if(join(a,ar,b,g))o.push_back({-1,g});undo(s);}
     if((int)o.size()<best){best=o.size();bx=x;bo=o;if(!best)return;}if(best==1)goto go;}
  go:;int k=kind_[bx/4],c=bx/4,r=bx%4;for(auto&q:bo){size_t s=st.size();if(q.first>=0){int c2=q.first/4,r2=q.first%4;int a=k?c2:c,ar=k?r2:r,b=k?c:c2;if(join(a,ar,b,q.second))rec();undo(s);}
     else{int nc=ncell++;newcell(nc,1-k);gone[nc]=false;left_[1-k]--;size_t os=OF.size();for(int i=0;i<4;i++)OF.push_back(nc*4+i);int a=k?nc:c,b=k?c:nc,ar=k?0:r;if(join(a,ar,b,q.second))rec();undo(s);OF.resize(os);left_[1-k]++;ncell--;}
     if(timeout_)return;}}

static uint64_t rs=88172645463325252ULL;static int R(int n){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs%n;}
int main(int ac,char**av){ // web K d slack secondsPerHole holes seed
 int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int e=0;e<4;e++){if(a==b||a==c||a==e||b==c||b==e||c==e)continue;int p[4]={a,b,c,e},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;for(int i=0;i<4;i++){P[k][i]=p[i];PI[k][p[i]]=i;}k++;}
 for(int g=0;g<12;g++)for(int r=0;r<4;r++)G3[r][P[g][r]].push_back(g);
 FILE*f=fopen(av[1],"r");fscanf(f,"%d",&n0);static int N0[MC][4],Gg[MC][4];int a,p,b,q0,q1,q2,q3;while(fscanf(f,"%d %d %d %d %d %d %d",&a,&p,&b,&q0,&q1,&q2,&q3)==7){int g=0;for(int i=0;i<12;i++)if(P[i][0]==q0&&P[i][1]==q1&&P[i][2]==q2)g=i;N0[a][p]=n0+b;Gg[a][p]=g;N0[n0+b][P[g][p]]=a;Gg[n0+b][P[g][p]]=g;}fclose(f);
 int K=atoi(av[2]),d=atoi(av[3]),slack=atoi(av[4]);tlim=atof(av[5]);int H=atoi(av[6]);rs^=(uint64_t)atoi(av[7])*7919;for(int i=0;i<20;i++)R(2);want0=true;
 auto reset=[&](){ncell=2*n0;for(int c=0;c<MC;c++)gone[c]=false;for(int c=0;c<ncell;c++){kind_[c]=c>=n0;for(int r=0;r<4;r++){nbr[c][r]=N0[c][r];gp[c][r]=Gg[c][r];}}};
 // walk one step along a loop through cell c entering face a, leaving face b, corner l
 auto stepf=[&](int&c,int&a,int&b,int&e){int nx=nbr[c][b],na,nb,ne;int*G=kind_[c]?PI[gp[c][b]]:P[gp[c][b]];na=G[b];nb=G[e];ne=G[a];c=nx;a=na;b=nb;e=ne;};
 reset();legal();Xold=X6;printf("%s: bend %+d | ",av[1],Xold);int full=0,any=0,zero=0,none=0,undec=0;long hist[4001]={0};static bool center[MC];
 for(int h=0;h<H;h++){reset();st.clear();OF.clear();int c0=R(ncell);vector<int> B={c0};vector<char> in(ncell,0);in[c0]=1;for(size_t i=0;i<B.size()&&(int)B.size()<K;i++)for(int r=0;r<4;r++){int m=nbr[B[i]][(r+h)%4];if(!in[m]&&(int)B.size()<K){in[m]=1;B.push_back(m);}}
  // old score of loops touching the hole
  vector<char> sn(ncell*64,0);int old=0;for(int c:B)for(int r=0;r<4;r++)for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||o==l||sn[E(c,r,o,l)])continue;int cc=c,A=r,b=o,e=l,len=0;do{sn[E(cc,A,b,e)]=1;len++;stepf(cc,A,b,e);}while(!(cc==c&&A==r&&b==o&&e==l));old+=f_(len);}
  old/=2;Cmax=old+slack;left_[0]=left_[1]=d;for(int c:B){gone[c]=true;left_[kind_[c]]++;}
  for(int c=0;c<ncell;c++)if(!gone[c])for(int r=0;r<4;r++)if(gone[N0[c][r]]){OF.push_back(c*4+r);}for(int x:OF)nbr[x/4][x%4]=-1;
  for(int x:OF){int c=x/4,r=x%4;for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||o==l)continue;int cc=c,A=r,b=o,e=l,len=1;while(nbr[cc][b]>=0){stepf(cc,A,b,e);len++;}mate[E(c,r,o,l)]=E(cc,b,A,e);clen[E(c,r,o,l)]=len;}}
  cost=0;olb=0;{long q=0;for(int x:OF)for(int o=0;o<4;o++)for(int l=0;l<4;l++)if(o!=x%4&&l!=x%4&&o!=l)q+=lb(clen[E(x/4,x%4,o,l)]);olb=q/2;}
  memset(hd,0,sizeof hd);sols=0;timeout_=false;nodes=0;t0=clock();rec();bool z=hd[2000]>0;int s=0;for(int i=0;i<4001;i++){hist[i]+=hd[i]>0;s+=hd[i];}
  if(z)zero++;else if(timeout_)undec++;else none++;any+=s>0;}
 printf("K %d add %d slack %d | places %d: zero-bend join %d, none (complete) %d, ran out of time %d | any legal join %d | places by change in bend:",K,2*d,slack,H,zero,none,undec,any);for(int i=0;i<4001;i++)if(hist[i])printf(" %+d:%ld",i-2000,hist[i]);puts("");}
