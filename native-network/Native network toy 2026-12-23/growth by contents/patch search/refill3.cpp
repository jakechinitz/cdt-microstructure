#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;typedef unsigned char u8;
static int L,n0;static int P[12][4],PI[12][4];static vector<int> G3[4][4];
// cells: id. kind 0 = A, 1 = B. face = cell*4+port. end = cell*64+r*16+o*4+l
static const int MC=5000;static int kind_[MC],nbr[MC][4],gp[MC][4];static bool gone[MC],openf[MC*4];static int mate[MC*64],clen[MC*64];
static inline int E(int c,int r,int o,int l){return c*64+r*16+o*4+l;}
static int cost=0,Cmax,ncell;static int left_[2];static long nodes=0,sols=0;static double tlim;static clock_t t0;static vector<int> OF;static bool timeout_=false;
static inline int f(int l){return (l-6)*(l-6)/4;}static inline int lb(int l){return l<=6?0:f((l+1)/2*2);}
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
static void emit(){if(!legal())return;sols++;int bend=0;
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
int main(int ac,char**av){ // L shape K d Cmax seconds out
  int LX,LY,LZ;sscanf(av[1],"%dx%dx%d",&LX,&LY,&LZ);const char*sh=av[2];int K=atoi(av[3]);int d=atoi(av[4]);Cmax=atoi(av[5]);tlim=atof(av[6]);strcpy(outp,av[7]);n0=LX*LY*LZ;t0=clock();
  int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int e=0;e<4;e++){if(a==b||a==c||a==e||b==c||b==e||c==e)continue;int p[4]={a,b,c,e},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;for(int i=0;i<4;i++){P[k][i]=p[i];PI[k][p[i]]=i;}k++;}
  for(int g=0;g<12;g++)for(int r=0;r<4;r++)G3[r][P[g][r]].push_back(g);
  auto id=[&](int X,int Y,int Z){return (X+LX)%LX+LX*((Y+LY)%LY+LY*((Z+LZ)%LZ));};
  for(int a=0;a<n0;a++){int X=a%LX,Y=a/LX%LY,Z=a/LX/LY;for(int j=0;j<4;j++){int b=n0+id(X+(j==1),Y+(j==2),Z+(j==3));nbr[a][j]=b;nbr[b][j]=a;gp[a][j]=0;}kind_[a]=0;kind_[n0+a]=1;}ncell=2*n0;
  // hole: ordered list of cells by distance from a centre
  int A0=id(LX/2,LY/2,LZ/2);vector<int> R;vector<int> src;
  if(sh[0]=='c')src={A0};else if(sh[0]=='b')src={A0,nbr[A0][0]};else if(sh[0]=='r'){int c=A0;int w[6]={0,1,2,0,1,2};for(int i=0;i<6;i++){src.push_back(c);c=nbr[c][w[i]];}}
  // distance in space: positions
  auto pos=[&](int c,double*p){int a=c%n0;double x=a%LX,y=a/LX%LY,z=a/LX/LY;double e[4][3]={{0,0,0},{1,1,0},{1,0,1},{0,1,1}};for(int i=0;i<3;i++)p[i]=x*e[1][i]+y*e[2][i]+z*e[3][i]-(c>=n0?.75*0+.5:0)*1.0;};
  double ce[3]={0,0,0};for(int s:src){double p[3];pos(s,p);for(int i=0;i<3;i++)ce[i]+=p[i]/src.size();}
  vector<pair<double,int>> D;for(int c=0;c<2*n0;c++){double p[3];pos(c,p);double q=0;if(sh[1]=='s'){int a=c%n0,x=a%LX,z=a/LX/LY,w=sh[2]-'0',h=sh[3]-'0';if(c>=n0){z-=sh[4]=='1';}q=(x>=1&&x<=w&&z>=1&&z<=h)?0:100;}else for(int i=0;i<3;i++)q+=(p[i]-ce[i])*(p[i]-ce[i]);D.push_back({q+c*1e-7,c});}sort(D.begin(),D.end());
  int mode=sh[1]=='1'; // cut one bond only
  if(mode){int a=A0,b=nbr[a][0];nbr[a][0]=nbr[b][0]=-1;OF={a*4,b*4};left_[0]=left_[1]=d;}
  else{for(int i=0;i<K;i++)gone[D[i].second]=true;if(sh[1]=='s'&&D[K-1].first>50){puts("shape");return 1;}left_[0]=left_[1]=d;for(int i=0;i<K;i++)left_[kind_[D[i].second]]++;
    for(int c=0;c<2*n0;c++)if(!gone[c])for(int r=0;r<4;r++)if(gone[nbr[c][r]])OF.push_back(c*4+r);for(int x:OF)nbr[x/4][x%4]=-1;}
  // chains outside the hole
  for(int x:OF){int c=x/4,r=x%4;for(int o=0;o<4;o++)for(int l=0;l<4;l++){if(o==r||l==r||o==l)continue;int cc=c,a=r,b=o,e=l,len=1; // leave cc through face b
      while(nbr[cc][b]>=0){int nx=nbr[cc][b];int na=b,nb=e,ne=a; /* identity join: (r,o,l)->(r,l,o) */cc=nx;a=na;b=nb;e=ne;len++;if(len>6){puts("chain");exit(1);}}
      mate[E(c,r,o,l)]=E(cc,b,a,e);clen[E(c,r,o,l)]=len;}}
  for(int x:OF){int c=x/4,r=x%4;for(int o=0;o<4;o++)for(int l=0;l<4;l++)if(o!=r&&l!=r&&o!=l){int e=E(c,r,o,l);if(mate[mate[e]]!=e||clen[mate[e]]!=clen[e]){puts("mate");exit(1);}}}
  rec();printf("hole %s %d cells, %zu faces, add %d, score <= %d: %s, legal %ld (torn %ld, pinched %ld), nodes %ld, %.0fs\n",sh,mode?0:K,OF.size(),2*d,Cmax,timeout_?"TIME LIMIT":"complete",sols,torn_,pinch_,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);}
