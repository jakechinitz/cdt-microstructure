#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#undef assert
#define assert(x) do{if(!(x)){fprintf(stderr,"FAIL %s line %d %s\n",__FILE__,__LINE__,#x);exit(39);}}while(0)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u64;
static u64 s_[4]={1,2,3,4};static inline u64 rl(u64 x,int k){return x<<k|x>>(64-k);}static inline u64 R(){u64 r=rl(s_[1]*5,7)*9,t=s_[1]<<17;s_[2]^=s_[0];s_[3]^=s_[1];s_[1]^=s_[2];s_[0]^=s_[3];s_[2]^=t;s_[3]=rl(s_[3],45);return r;}static inline double U(){return(R()>>11)*0x1p-53;}static inline int RI(int n){return (int)(U()*n);}
#define MC 200000
#define MV 30000
#define HB 18
static unsigned short groups[MC];
static int C[MC][5],apos[MC],alive[MC],fre[MC],nfre,N4,N0;           // pieces
static int *st[MV],sn[MV],sc[MV],spos[MC][5];static int vfre[MV],nv;  // stars of points
static int plain=0,skip=0;
// face table: key -> count, xor of pieces, label (edges)
typedef struct{u64 k;int c;int x;int l;int w;}H;static H *T;static const u64 M=(1ull<<HB)-1;
static inline u64 hs(u64 k){k*=0x9e3779b97f4a7c15ULL;return(k^(k>>29))*0xbf58476d1ce4e5b9ULL>>(64-HB);}
static H*fnd(u64 k){u64 i=hs(k);while(T[i].k&&T[i].k!=k)i=(i+1)&M;return T[i].k?&T[i]:0;}
static H*ins(u64 k){u64 i=hs(k);while(T[i].k&&T[i].k!=k)i=(i+1)&M;if(!T[i].k){T[i].k=k;T[i].c=T[i].x=0;T[i].l=0;T[i].w=0;}return&T[i];}
static void era(H*h){u64 i=h-T,j=i;for(;;){j=(j+1)&M;if(!T[j].k)break;u64 k=hs(T[j].k);if((j>i&&(k<=i||k>j))||(j<i&&(k<=i&&k>j))){T[i]=T[j];i=j;}}T[i].k=0;}
static void srt(int*a,int n){for(int i=1;i<n;i++){int v=a[i],j=i;while(j&&a[j-1]>v){a[j]=a[j-1];j--;}a[j]=v;}}
// Fixed-size sorting network, preserving the original 15-bit encoding.
static inline void order2(int *x,int*y){int a=*x,b=*y;*x=a<b?a:b;*y=a<b?b:a;}
static inline u64 key(const int*v,int n){
 int a=v[0];
 if(n==1)return a+1;
 int b=v[1];order2(&a,&b);
 u64 ab=((u64)(a+1)<<15)|(b+1);
 if(n==2)return ab;
 int c=v[2];
 if(n==3){
   order2(&b,&c);order2(&a,&b);
   return ((u64)(a+1)<<30)|((u64)(b+1)<<15)|(c+1);
 }
 int d=v[3];order2(&c,&d);order2(&a,&c);order2(&b,&d);order2(&b,&c);
 return ((u64)(a+1)<<45)|((u64)(b+1)<<30)|((u64)(c+1)<<15)|(d+1);
}

// labels: d(u,v)=+1 v is later than u, -1 earlier, 0 space-like. pending labels first
// With n<=40, the largest moved patch is a k=3 star after splitting:
 // 6+5n<=206 distinct edges. The k=2 bound is 8+3n<=128. See AUDIT.md.
 #define ROLLBACK_EDGES 11000
 static int pe[ROLLBACK_EDGES][3],np;static inline int raw(int u,int v){int a[2]={u,v};H*h=fnd(key(a,2));if(!h)return 9;return u<v?h->l:-h->l;}
static inline int d(int u,int v){for(int i=0;i<np;i++){if(pe[i][0]==u&&pe[i][1]==v)return pe[i][2];if(pe[i][0]==v&&pe[i][1]==u)return-pe[i][2];}return raw(u,v);}
static int pw[ROLLBACK_EDGES];static inline int WW(int u,int v){int a[2]={u,v};H*h=fnd(key(a,2));return !h?0:u<v?h->w:-h->w;}
static int adj(int u,int v){int a[2]={u,v};return fnd(key(a,2))!=0;}
static const int subface[30][4]={{0},{1},{2},{3},{4},{0,1},{0,2},{1,2},{0,3},{1,3},{2,3},{0,4},{1,4},{2,4},{3,4},{0,1,2},{0,1,3},{0,2,3},{1,2,3},{0,1,4},{0,2,4},{1,2,4},{0,3,4},{1,3,4},{2,3,4},{0,1,2,3},{0,1,2,4},{0,1,3,4},{0,2,3,4},{1,2,3,4}};
static const int beginface[]={0,0,5,15,25,30};
static void addc(const int*v){ PROF(6);int c=fre[--nfre];groups[c]=0;memcpy(C[c],v,20);apos[c]=N4;assert(N4<10000);alive[N4++]=c;for(int i=0;i<5;i++){int x=v[i];if(sn[x]==sc[x]){sc[x]=sc[x]?2*sc[x]:16;st[x]=realloc(st[x],4*sc[x]);}if(!sn[x])N0++;spos[c][i]=sn[x];st[x][sn[x]++]=c;}
 for(int k=2;k<=4;k++)for(int m=beginface[k];m<beginface[k+1];m++){const int*t=subface[m];int a[4]={v[t[0]],v[t[1]],v[t[2]],v[t[3]]};H*h=ins(key(a,k));if(k==2&&!h->c){int x=a[0]<a[1]?a[0]:a[1],y=a[0]+a[1]-x;for(int i=0;i<np;i++){if(pe[i][0]==x&&pe[i][1]==y){h->l=pe[i][2];h->w=pw[i];}if(pe[i][0]==y&&pe[i][1]==x){h->l=-pe[i][2];h->w=-pw[i];}}}h->c++;h->x^=c;}}
static void delc(int c){ PROF(7);int*v=C[c];for(int k=2;k<=4;k++)for(int m=beginface[k];m<beginface[k+1];m++){const int*t=subface[m];int a[4]={v[t[0]],v[t[1]],v[t[2]],v[t[3]]};H*h=fnd(key(a,k));h->x^=c;if(!--h->c)era(h);}
 for(int i=0;i<5;i++){int x=v[i],p=spos[c][i],l=st[x][--sn[x]];st[x][p]=l;for(int j=0;j<5;j++)if(C[l][j]==x)spos[l][j]=p;if(!sn[x])N0--;}
 int l=alive[--N4];alive[apos[c]]=l;apos[l]=apos[c];fre[nfre++]=c;}
static inline int has(int c,int v){for(int i=0;i<5;i++)if(C[c][i]==v)return 1;return 0;}
// No saved pointer into T. The lookup table can relocate entries on erase.
static inline int local_has(int c,int x){
 const int *v=C[c];
 return (v[0]==x)|(v[1]==x)|(v[2]==x)|(v[3]==x)|(v[4]==x);
}
static int star(const int*f,int k,int*o,int mx){ PROF(8);
 int j=0;
 for(int i=1;i<k;i++)if(sn[f[i]]<sn[f[j]])j=i;
 int b=f[j],n=0,rest[5],s=0;
 for(int i=0;i<k;i++)if(i!=j)rest[s++]=f[i];
 for(int i=0;i<sn[b];i++){
   int c=st[b][i];int ok=!s||local_has(c,rest[0]);
   if(ok&&s>=2)ok=local_has(c,rest[1]);
   if(ok&&s>=3)ok=local_has(c,rest[2]);
   if(ok&&s>=4)ok=local_has(c,rest[3]);
   if(ok){if(n>=mx)return mx+1;o[n++]=c;}
 }
 return n;
}
// One cached pair of bitsets per live simplex. Zero means invalid.
// Given the sign test, the time edges are a complete bipartite graph.
static inline unsigned parts(int c){
 unsigned old=groups[c];if(old)return old;
 const int *p=C[c];unsigned lo=0,hi=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
    int z=raw(p[i],p[j]);
    if(z>0){lo|=1u<<i;hi|=1u<<j;}
    if(z<0){lo|=1u<<j;hi|=1u<<i;}
 }
 assert(lo && hi && !(lo&hi));
 return groups[c]=lo|(hi<<5);
}
static inline int where_in(const int*p,int x){
 return p[0]==x?0:p[1]==x?1:p[2]==x?2:p[3]==x?3:4;
}
static inline int side_cached(int c,int x){
 unsigned b=parts(c);unsigned bit=1u<<where_in(C[c],x);
 return !!(b&bit)-!!((b>>5)&bit);
}
// Deduplicate local faces by their complete vertex keys. A collision never
// means equality. A saturated direct slot merely repeats the original check.
typedef struct {u64 id;unsigned gen;} MemoKey;
static inline int seen_here(MemoKey *tab,unsigned gen,u64 q){
 MemoKey *e=tab+((q*0x9e3779b97f4a7c15ULL)>>51);
 if(e->gen==gen&&e->id==q)return 1;
 e->gen=gen;e->id=q;return 0;
}

// signs in a piece: +1 later end, -1 earlier end, 0. returns 0 if not one of the six types
static int signs(const int*v,int*g){ PROF(9);int L[5][5],any=0;for(int i=0;i<5;i++)g[i]=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int q=d(v[i],v[j]);if(q==9)return 0;L[i][j]=q;L[j][i]=-q;if(q){any=1;int gi=-q,gj=q;if((g[i]&&g[i]!=gi)||(g[j]&&g[j]!=gj))return 0;g[i]=gi;g[j]=gj;}}if(!any)return 0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(g[i]*g[j]<0&&!L[i][j])return 0;return 1;}
static int col[MV],uf[MV];static unsigned int lst[MV],stp=0;static int fd(int x){while(uf[x]!=x)x=uf[x]=uf[uf[x]];return x;}
static u64*eh;static unsigned int*es_,estp=0;
static int cone_original(const int*f,int k){ // f all space-like. one past, one future, one space region
 static int o[MC];int n;if(k==1){n=sn[f[0]];memcpy(o,st[f[0]],4*n);}else n=star(f,k,o,MC-2);if(!n)return 1;if(++stp==0){memset(lst,0,sizeof lst);stp=1;}int nl=0,cr=0,cnt[3]={0};if(++estp==0){memset(es_,0,(1<<20)*sizeof(*es_));estp=1;}int Vp=0,Vm=0,Ep=0,Em=0,Fp=0,Fm=0;
 for(int i=0;i<n;i++){int w[4],m=0,cc[4];for(int j=0;j<5;j++){int v=C[o[i]][j],in=0;for(int a=0;a<k;a++)in|=f[a]==v;if(in)continue;if(lst[v]!=stp){lst[v]=stp;uf[v]=v;int q=0;for(int a=0;a<k&&!q;a++)q=d(f[a],v);col[v]=q;cnt[q+1]++;nl++;}cc[m]=col[v];w[m++]=v;}
  for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){if(cc[a]==cc[b]){int x=fd(w[a]),y=fd(w[b]);if(x!=y){uf[x]=y;cnt[cc[a]+1]--;}}else{if(cc[a]*cc[b])return 0;cr++;
    if(k==1){int s=cc[a]+cc[b];u64 e=w[a]<w[b]?(u64)w[a]<<20|w[b]:(u64)w[b]<<20|w[a];u64 h=(e*0x9e3779b97f4a7c15ULL)>>44;while(es_[h]==estp&&eh[h]!=e)h=(h+1)&0xfffff;if(es_[h]!=estp){es_[h]=estp;eh[h]=e;if(s>0)Vp++;else Vm++;}}}}
  if(k==1){for(int a=0;a<4;a++){int s=0,z=0;for(int b=0;b<4;b++)if(b!=a){s+=cc[b];z+=cc[b]!=0;}if(z&&z<3){if(s>0)Ep++;else Em++;}}int s=0,z=0;for(int b=0;b<4;b++){s+=cc[b];z+=cc[b]!=0;}if(z&&z<4){if(s>0)Fp++;else Fm++;}}}
 if(cnt[0]!=1||cnt[2]!=1)return 0;if(k==3)return cr==4;if(cnt[1]!=1)return 0;if(k==1)return Vp-Ep/2+Fp==2&&Vm-Em/2+Fm==2;return 1;}
// Exact vertex link. Within each incident four-simplex, the four opposite
// vertices split into neutral and at most one non-neutral colour. Use one
// bit per vertex within each colour, falling back on the reference for >64.
static int link_vertex(int center){
 typedef struct {unsigned epoch;int index;} Name;
 static Name tag[MV];static unsigned epoch;
 if(++epoch==0){memset(tag,0,sizeof tag);epoch=1;}
 int count[3]={0},E[3]={0},F[3]={0};
 u64 links[3][64],cross[3][64];
 for(int i=0;i<sn[center];i++){
    int c=st[center][i], *p=C[c];
    unsigned b=parts(c),v=1u<<where_in(p,center);
    unsigned mask=(b&v)?(b>>5):((b>>5)&v)?b&31:0;
    int side=(b&v)?2:0;
    u64 bits[3]={0};
    for(unsigned left=31^v;left;left&=left-1){
       int j=__builtin_ctz(left),x=p[j],which=(mask>>j&1)?side:1;
       if(tag[x].epoch!=epoch){
          int z=count[which]++;
          if(z==64)return -1;
          tag[x]=(Name){epoch,z};links[which][z]=cross[which][z]=0;
       }
       bits[which]|=1ULL<<tag[x].index;
    }
    // The cliques define connectivity. An oriented mixed pair has one
    // non-neutral endpoint, so a set of neutral neighbours counts it once.
    u64 a=bits[1],t=bits[side];
    for(u64 q=a;q;q&=q-1)links[1][__builtin_ctzll(q)]|=a;
    for(u64 q=t;q;q&=q-1){
       int z=__builtin_ctzll(q);links[side][z]|=t;cross[side][z]|=a;
    }
    if(a&&t){F[side]++;E[side]+=3+(__builtin_popcount(mask)==2);}
 }
 for(int j=0;j<3;j++){
    if(!count[j])return 0;
    u64 visited=1,front=1;
    while(front){
      int a=__builtin_ctzll(front);front&=front-1;
      front|=links[j][a]&~visited;visited|=links[j][a];
    }
    if(__builtin_popcountll(visited)!=count[j])return 0;
    if(j!=1){
       int V=0;for(int h=0;h<count[j];h++)V+=__builtin_popcountll(cross[j][h]);
       if(V-E[j]/2+F[j]!=2)return 0;
    }
 }
 return 1;
}
static int cone(const int*f,int k){ PROF(4);
 if(k!=1||np||!sn[f[0]])return cone_original(f,k);
 int z=link_vertex(f[0]);
 if(z<0)return cone_original(f,k);
#ifdef VERIFY_LOCAL
 assert(z==cone_original(f,k));
#endif
 return z;
}

static long why[8];
static int okw(const int*w,int c1){ // wall w (4 points): opposite sides if space-like
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(d(w[i],w[j]))return 1;H*h=fnd(key(w,4));if(h->c!=2)return 0;int c2=h->x^c1,s=0;for(int z=0;z<2;z++){int c=z?c2:c1,g=0;for(int i=0;i<5;i++){int v=C[c][i];if(v!=w[0]&&v!=w[1]&&v!=w[2]&&v!=w[3])for(int j=0;j<4&&!g;j++)g=d(w[j],v);}if(!g)return 0;s+=g;}return s==0;}
static int touched(int(*A)[5],int na){ PROF(5); // all faces of the listed pieces that still exist
 static MemoKey seen[8192];static unsigned gen;if(++gen==0){memset(seen,0,sizeof seen);gen=1;}
 for(int k=4;k>=1;k--)for(int i=0;i<na;i++)for(int m=beginface[k];m<beginface[k+1];m++){
   const int*t=subface[m];int *p=A[i];int a[4]={p[t[0]],p[t[1]],p[t[2]],p[t[3]]};u64 q=key(a,k);if(seen_here(seen,gen,q))continue;
   if(k==1){if(!sn[a[0]])continue;if(!cone(a,1)){why[1]++;return 0;}continue;}H*h=fnd(q);if(!h)continue;
   if(k==4){if(h->c!=2){printf("wall count %d\n",h->c);exit(1);}if(d(a[0],a[1])||d(a[0],a[2])||d(a[0],a[3])||d(a[1],a[2])||d(a[1],a[3])||d(a[2],a[3]))continue;
   int c=-1;for(int z=0;z<sn[a[0]];z++){int x=st[a[0]][z];if(local_has(x,a[1])&&local_has(x,a[2])&&local_has(x,a[3])){c=x;break;}}if(!okw(a,c)){why[4]++;return 0;}continue;}
   int s=1;for(int x=0;x<k&&s;x++)for(int y=x+1;y<k;y++)if(d(a[x],a[y]))s=0;if(s&&!cone(a,k)){why[k]++;return 0;}}
 return 1;}
static int old_[1024][5],nw[1024][5],no,nn_;static long tr[16],ac[16];
static double K0,K4,EPS;static int TG,MAXV=1<<30,MAXN=1<<30;
static double dW(int dn0,int dn4){if(N4+dn4>MAXN)return 0;double a=N4-TG,b=N4+dn4-TG;return exp(K0*dn0-K4*dn4-EPS*(b*b-a*a));}
// swap old for new pieces, test, undo if bad
#include "../Local time trades/fixed_guard.h"
#include "correct.h"
static int hook=0;static int doit(double acc){ PROF(12);if(hook){int e=nn_-no;if(!((N4==60&&(e==2||e==4))||(N4!=60&&N4+e==60)))return 0;}if(N4+nn_-no>MC)return 0;int g[5];if(U()>=acc)return 0;if(!plain)for(int i=0;i<nn_;i++)if(!signs(nw[i],g)){why[5]++;return 0;}
 before(old_,no);
 int ids_old[1024];int oe[ROLLBACK_EDGES][3],ow[ROLLBACK_EDGES],noe=0,cs[1024];
 for(int i=0;i<no;i++){for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){int u=old_[i][a],v=old_[i][b],dup=0;for(int z=0;z<noe;z++)dup|=oe[z][0]==u&&oe[z][1]==v||oe[z][0]==v&&oe[z][1]==u;if(!dup&&noe<ROLLBACK_EDGES){oe[noe][0]=u;oe[noe][1]=v;ow[noe]=WW(u,v);oe[noe++][2]=raw(u,v);}else if(!dup)return 0;}int n=star(old_[i],5,cs,4);ids_old[i]=cs[0];if(n!=1){printf("old piece %d\n",n);exit(1);}}
 for(int i=0;i<no;i++){delc(ids_old[i]);}for(int i=0;i<nn_;i++)addc(nw[i]);np=0;
 int ok=1;if(!plain){static int A[2048][5];memcpy(A,old_,20*no);memcpy(A+no,nw,20*nn_);ok=touched(A,no+nn_);if(ok)ok=testweight(nw,nn_);if(ok&&FIX)ok=guard();if(ok)commit_weight();}
 if(!ok){for(int i=0;i<nn_;i++){star(nw[i],5,cs,4);delc(cs[0]);}np=noe;memcpy(pe,oe,sizeof(int)*3*noe);memcpy(pw,ow,sizeof(int)*noe);for(int i=0;i<no;i++)addc(old_[i]);np=0;}
 return ok;}
static void setp(int u,int v,int l){pw[np]=0;pe[np][0]=u;pe[np][1]=v;pe[np++][2]=l;}
// odds that the label rule gives labels lab[] (from new point m to pts[]) for face F (first k of pts)
static double qlab(const int*pts,int n,int k,const int*lab){if(plain)return 1;double q=0,tw=k==2&&d(pts[0],pts[1])?.45:.9;
 for(int w=0;w<k;w++){int ok=lab[w]==0;for(int i=0;i<n&&ok;i++)if(i!=w)ok=lab[i]==d(pts[w],pts[i]);q+=ok*tw/k;}
 if(k==2){int t=d(pts[0],pts[1]);if(t){int ok=lab[0]==-t&&lab[1]==t;for(int i=2;i<n&&ok;i++)ok=lab[i]==0;q+=ok*.45;}}
 return q+.1*pow(3,-n);}
static int cmpc[8];
static int VLs[3];static int nval(int (*c)[5],int n,int u,int v){if(plain){VLs[0]=0;return 1;}int g[5],m=0;for(int L=-1;L<=1;L++){int ok=1;pe[0][0]=u;pe[0][1]=v;pe[0][2]=L;np=1;for(int i=0;i<n&&ok;i++)ok=signs(c[i],g);if(ok)VLs[m++]=L;}np=0;return m;}
static int propose_step(){np=0;no=nn_=0;double um=U()*(plain?.98:1);int mv=um<.38?0:um<.54?3:um<.70?4:um<.98?5:6,c=alive[RI(N4)],p[5],o[64];memcpy(p,C[c],20);for(int i=4;i>0;i--){int j=RI(i+1),t=p[i];p[i]=p[j];p[j]=t;}
 if(mv<4&&mv<2+0*mv){}
 if(mv<=2){ // put a point in face F of k points (mv 0,1), take it out (mv 2 handled below)
 }
 int kind=mv<3?0:mv==3?1:mv==4?2:mv==5?3:4;if(skip>>kind&1)return 0;
 if(kind==0){double uk=U();int k=uk<.33?2:uk<.66?3:uk<.98?4:5,in=R()&1;
  if(in){tr[k]++;if(!nv)return 0;int n=star(p,k,o,40);if(n>40)return 0;if(N0>=MAXV)return 0;int m;do m=vfre[RI(nv)];while(0);
   int pts[64],np_=k;memcpy(pts,p,4*k);for(int i=0;i<n;i++)for(int j=0;j<5;j++){int v=C[o[i]][j],s=0;for(int z=0;z<np_;z++)s|=pts[z]==v;if(!s)pts[np_++]=v;}
   int lab[64];if(plain)memset(lab,0,sizeof lab);else{double u=U(),tw=k==2&&d(p[0],p[1])?.45:.9;if(u<tw){int w=RI(k);for(int i=0;i<np_;i++)lab[i]=i==w?0:d(pts[w],pts[i]);for(int i=0;i<np_;i++)if(lab[i]==9)return 0;}else if(u<.9){int t=k==2?d(p[0],p[1]):0;if(!t)return 0;for(int i=0;i<np_;i++)lab[i]=0;lab[0]=-t;lab[1]=t;}else for(int i=0;i<np_;i++)lab[i]=RI(3)-1;}
   double q=qlab(pts,np_,k,lab);int nF=1;if(k==2&&!plain){static int cc[64][5];for(int i=0;i<n;i++)memcpy(cc[i],C[o[i]],20);nF=nval(cc,n,p[0],p[1]);if(!nF){printf("nF");exit(1);}}for(int i=0;i<n;i++){memcpy(old_[no++],C[o[i]],20);for(int z=0;z<k;z++){for(int j=0;j<5;j++)nw[nn_][j]=C[o[i]][j]==p[z]?m:C[o[i]][j];nn_++;}}
   if(np_>60)return 0;for(int i=0;i<np_;i++){setp(m,pts[i],lab[i]);pw[np-1]=i?WW(pts[0],pts[i]):0;}int dn=(k-1)*n;double a=dW(1,dn)*N4/(N4+dn)/q*(1./nF);if(doit(a)){ac[k]++;for(int i=0;i<nv;i++)if(vfre[i]==m){vfre[i]=vfre[--nv];break;}return 1;}return 0;}
  tr[k+5]++;int m=p[0];if(sn[m]>40*k)return 0; // F minus one point = p[1..k-1]
  int w[4]={p[0],0,0,0},z=1;for(int i=2;i<5;i++)w[z++]=p[i];H*h=fnd(key(w,4));int c2=h->x^c,v=-1;for(int j=0;j<5;j++)if(C[c2][j]!=w[0]&&C[c2][j]!=w[1]&&C[c2][j]!=w[2]&&C[c2][j]!=w[3])v=C[c2][j];
  int F[5];for(int i=1;i<k;i++)F[i-1]=p[i];F[k-1]=v;for(int i=0;i<k-1;i++)if(F[i]==v)return 0;for(int i=k;i<5;i++)if(p[i]==v)return 0;if(sn[m]%k)return 0;int n=sn[m]/k;if(n>40)return 0;
  int ls[64][5],nl=0;for(int i=0;i<sn[m];i++){int*q=C[st[m][i]],cn=0,hv=0;for(int j=0;j<5;j++)for(int a=0;a<k;a++)if(q[j]==F[a]){cn++;hv|=a==k-1;}if(cn!=k-1)return 0;if(!hv){if(nl>=n)return 0;int e=0;for(int j=0;j<5;j++){int inF=q[j]==m;for(int a=0;a<k;a++)inF|=q[j]==F[a];if(!inF)ls[nl][e++]=q[j];}if(e!=5-k)return 0;nl++;}}
  if(nl!=n)return 0;int pts[64],np_=k;memcpy(pts,F,4*k);for(int i=0;i<nl;i++)for(int g=0;g<k;g++){int q[5],e=0;q[e++]=m;for(int a=0;a<k;a++)if(a!=g)q[e++]=F[a];for(int j=0;j<5-k;j++)q[e++]=ls[i][j];int t[4];if(star(q,5,t,3)!=1)return 0;}
  for(int i=0;i<nl;i++)for(int j=0;j<5-k;j++){int s=0;for(int y=0;y<np_;y++)s|=pts[y]==ls[i][j];if(!s)pts[np_++]=ls[i][j];}
  if(k<5?(fnd(key(F,k))!=0):(star(F,5,o,2)>0))return 0;if(np_>60)return 0;
  // if F is an edge its label must be guessed from the rule: twin or split
  double q=0;int lab[64];for(int i=0;i<np_;i++)lab[i]=d(m,pts[i]);int choices[3],nc=1;choices[0]=0;double ql=1;
  if(k==2&&!plain){nc=3;choices[1]=1;choices[2]=-1;for(int i=0;i<nl;i++){memcpy(nw[i],F,4*k);for(int j=0;j<5-k;j++)nw[i][k+j]=ls[i][j];}int nL=nval(nw,nl,F[0],F[1]);if(!nL)return 0;int L=VLs[RI(nL)];setp(F[0],F[1],L);pw[np-1]=WW(F[0],m)+WW(m,F[1]);ql=1./nL;}
  q=qlab(pts,np_,k,lab);if(plain)q=1;for(int i=0;i<sn[m];i++)memcpy(old_[no++],C[st[m][i]],20);for(int i=0;i<nl;i++){memcpy(nw[nn_],F,4*k);for(int j=0;j<5-k;j++)nw[nn_][k+j]=ls[i][j];nn_++;}
  int dn=-(k-1)*n;double a=dW(-1,dn)*N4/(N4+dn)*q/ql;(void)nc;if(doit(a)){ac[k+5]++;vfre[nv++]=m;return 1;}return 0;}
 if(kind==1){tr[11]++;int w[4];memcpy(w,p,16);H*h=fnd(key(w,4));int c2=h->x^c,x=p[4],y=-1;for(int j=0;j<5;j++){int q=C[c2][j];if(q!=w[0]&&q!=w[1]&&q!=w[2]&&q!=w[3])y=q;}if(adj(x,y))return 0;memcpy(old_[0],C[c],20);memcpy(old_[1],C[c2],20);no=2;for(int g=0;g<4;g++){int e=0;for(int j=0;j<4;j++)if(j!=g)nw[g][e++]=w[j];nw[g][3]=x;nw[g][4]=y;}nn_=4;int nL=nval(nw,4,x,y);if(!nL)return 0;int l=VLs[RI(nL)];setp(x,y,l);pw[np-1]=WW(x,w[0])+WW(w[0],y);
  double a=dW(0,2)*(4./(N4+2)/10)/(2./N4/5/nL);if(doit(a)){ac[11]++;return 1;}return 0;}
 if(kind==2){tr[12]++;int n=star(p,2,o,4);if(n!=4)return 0;int L[4],nl=0;for(int i=0;i<4;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1])continue;int s=0;for(int z=0;z<nl;z++)s|=L[z]==v;if(!s){if(nl==4)return 0;L[nl++]=v;}}if(nl!=4||fnd(key(L,4)))return 0;for(int i=0;i<4;i++)memcpy(old_[no++],C[o[i]],20);for(int i=0;i<2;i++){memcpy(nw[i],L,16);nw[i][4]=p[i];}nn_=2;
  int nL=nval(old_,4,p[0],p[1]);double a=dW(0,-2)*(2./(N4-2)/5/nL)/(4./N4/10);if(doit(a)){ac[12]++;return 1;}return 0;}
 if(kind==3){tr[13]++;int n=star(p,3,o,3);if(n!=3)return 0;int L[3],nl=0;for(int i=0;i<3;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1]||v==p[2])continue;int s=0;for(int z=0;z<nl;z++)s|=L[z]==v;if(!s){if(nl==3)return 0;L[nl++]=v;}}if(nl!=3||fnd(key(L,3)))return 0;for(int i=0;i<3;i++)memcpy(old_[no++],C[o[i]],20);for(int i=0;i<3;i++){memcpy(nw[i],L,12);nw[i][3]=p[i];nw[i][4]=p[(i+1)%3];}nn_=3;if(doit(1)){ac[13]++;return 1;}return 0;}
 tr[14]++;if(hook)return 0;int n=star(p,2,o,60);if(n>60)return 0;int l=d(p[0],p[1]),l2=(l+2+RI(2))%3-1;setp(p[0],p[1],l2);int g[5];for(int i=0;i<n;i++)if(!signs(C[o[i]],g)){why[5]++;np=0;return 0;}np=0;H*h=fnd(key(p,2));int sv=h->l;static int A[64][5];for(int i=0;i<n;i++)memcpy(A[i],C[o[i]],20);before(A,n);h->l=p[0]<p[1]?l2:-l2;for(int z=0;z<n;z++)groups[o[z]]=0;if(touched(A,n)&&testweight(A,n)){commit_weight();ac[14]++;return 1;}h=fnd(key(p,2));h->l=sv;for(int z=0;z<n;z++)groups[o[z]]=0;return 0;}
static int step(void){ PROF(20);int accepted=propose_step();np=0;return accepted;}
static void init(){T=calloc(M+1,sizeof(H));eh=malloc(8<<20);es_=calloc(1<<20,4);nfre=0;for(int i=MC-1;i>=0;i--)fre[nfre++]=i;}

static void prod(int nt,int S3[][4],int n3,int nv3){for(int t=0;t<nt;t++)for(int o=0;o<n3;o++)for(int i=0;i<4;i++){int v[5],tt[5],e=0;for(int j=0;j<=i;j++){tt[e]=t;v[e++]=nv3*t+S3[o][j];}for(int j=i;j<4;j++){tt[e]=t+1;v[e++]=nv3*((t+1)%nt)+S3[o][j];}np=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){setp(v[a],v[b],tt[a]==tt[b]?0:1);pw[np-1]=(tt[a]<nt&&tt[b]==nt);}addc(v);np=0;}nv=0;for(int i=MV-1;i>=nv3*nt;i--)vfre[nv++]=i;}
static int S3[4000][4];
static void seed(int nt,int p){int n=0;if(!p){for(int o=0;o<5;o++){int e=0;for(int i=0;i<5;i++)if(i!=o)S3[n][e++]=i;n++;}prod(nt,S3,5,5);return;}
 for(int i=0;i<p;i++)for(int j=0;j<p;j++){int a[4]={i,(i+1)%p,p+j,p+(j+1)%p};srt(a,4);memcpy(S3[n++],a,16);}prod(nt,S3,n,2*p);}
static void dump(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N4;i++){int*v=C[alive[i]];fprintf(f,"%d %d %d %d %d",v[0],v[1],v[2],v[3],v[4]);for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)fprintf(f," %d",d(v[a],v[b]));fprintf(f,"\n");}fclose(f);}
// Proposal on a vertex x. The original ID stays with the earlier copy.
// Choose primary vertex by a random simplex corner. Pick split vs merge 1/2.
// Neutral tetrahedra are assigned together to one side, by a fair coin.
#define CAP 1024
static int mark[MV],on[MV],val[MV],vs[MV],nvs;
static int fid[MC],sgn[CAP],dual_[CAP][4];
static int cut[CAP][3],nt;
static double lastA; static int lastY,lastNeutral,lastCut;
static long long splitn,mergen,attempt[2],legalcoin[2];
static void reset_(void){for(int i=0;i<nvs;i++){int j=vs[i];mark[j]=on[j]=0;}nvs=0;np=no=nn_=nt=0;}
static int remember(int x,int l,int b){
 if(!mark[x]){mark[x]=1;vs[nvs++]=x;val[x]=l;}
 if(val[x]!=l)return 0;
 on[x]|=b;return 1;
}
// Closed triangular 2-manifold with exactly one component and Euler=2.
// Each connected vertex link must be a cycle.
static int sphere_(void){ PROF(31);
 if(nt<4||nt%2)return 0;
 static int ids[MV],used[MV],tick,tri[CAP][3],nb[CAP][3];
 if(tick>=2000000000){memset(used,0,sizeof used);tick=0;}++tick;
 int v=0;
 for(int i=0;i<nt;i++)for(int j=0;j<3;j++){
  int a=cut[i][j];if(used[a]!=tick){used[a]=tick;ids[a]=v++;}
  tri[i][j]=ids[a];nb[i][j]=-1;
 }
 if(v!=nt/2+2)return 0;
 for(int i=0;i<nt;i++)for(int j=0;j<3;j++){
  if(nb[i][j]!=-1)continue;
  int x=tri[i][j],y=tri[i][(j+1)%3];
  for(int u=i+1;u<nt;u++)for(int a=0;a<3;a++){
   int r=tri[u][a],s=tri[u][(a+1)%3];
   if((x==r&&y==s)||(x==s&&y==r)){
    if(nb[i][j]!=-1||nb[u][a]!=-1)return 0;
    nb[i][j]=u;nb[u][a]=i;
   }
  }
  if(nb[i][j]<0)return 0;
 }
 for(int a=-1;a<v;a++){
  int q[CAP],seen[CAP]={0},m=0,total=0;
  for(int i=0;i<nt;i++)if(a==-1||tri[i][0]==a||tri[i][1]==a||tri[i][2]==a){
   if(!total){q[m++]=i;seen[i]=1;}total++;
  }
  for(int i=0;i<m;i++)for(int j=0;j<3;j++){
   int h=q[i],k=nb[h][j];
   if((a<0||tri[h][j]==a||tri[h][(j+1)%3]==a)&&!seen[k]){seen[k]=1;q[m++]=k;}
  }
  if(m!=total)return 0;
 }
 return 1;
}
static int only(int x,int sign){ PROF(25);
 int y=-1;
 for(int i=0;i<sn[x];i++)for(int j=0;j<5;j++){
  int v=C[st[x][i]][j];if(v==x||v==y)continue;
  if(raw(x,v)==sign){if(y>=0)return -1;y=v;}
 }
 return y;
}
// No additional simplex in link(x) intersect link(y) beyond link(xy).
static int link_ok(int x,int y){ PROF(27);
 for(int i=0;i<sn[x];i++){
  int c=st[x][i];if(has(c,y))continue;
  int v[4],l=0;for(int j=0;j<5;j++)if(C[c][j]!=x)v[l++]=C[c][j];
  for(int b=1;b<16;b++){
   int u[6]={y},n=1,o[2];
   for(int j=0;j<4;j++)if(b>>j&1)u[n++]=v[j];
   if(n<5?!fnd(key(u,n)):!star(u,n,o,1))continue;
   if(n==5)return 0;
   u[n++]=x;
   if(n<5?!fnd(key(u,n)):!star(u,n,o,1))return 0;
  }
 }
 return 1;
}
static int split_(int x,int y,int neutral,int force){ PROF(29);
 int n=sn[x];if(n>=CAP||!n||!nv||N0>=MAXV)return 0;
 int ns=0,neg=0,pos=0;
 for(int i=0;i<n;i++){
  int c=st[x][i],l=0;fid[c]=i;
  l=side_cached(c,x);
  ns|=!l;if(!l)l=neutral;
  neg+=l<0;pos+=l>0;sgn[i]=l;
 }
 if(!neg||!pos)return 0;
 for(int i=0;i<n;i++){
  int c=st[x][i],w[4]={x};memcpy(old_[no++],C[c],20);
  for(int j=0;j<5;j++){
   int u=C[c][j];nw[nn_][j]=u==x&&sgn[i]>0?y:u;
   if(u==x)continue;
   unsigned sb=parts(c);int t=!ns||side_cached(c,x)?(sgn[i]>0?(int)((sb>>(5+j))&1):-((int)(sb>>j)&1)):0;
   if(!remember(u,t,sgn[i]<0?1:2))return 0;
   if(sgn[i]>0)continue;
   int a=1;for(int k=0;k<5;k++)if(k!=j&&C[c][k]!=x)w[a++]=C[c][k];
   int f=fnd(key(w,4))->x^c;
   if(sgn[fid[f]]<0)continue;
   if(n+nt>=CAP)return 0;
   for(int k=1;k<=3;k++){
    if(raw(x,w[k])||raw(w[k],w[k%3+1]))return 0;
    cut[nt][k-1]=w[k];
   }
   nt++;
  }nn_++;
 }
 if(nt<4||N4+nt>MC)return 0;
 lastA=dW(1,nt)*((neg+nt)/(double)n)*(N4/(double)(N4+nt))*(ns?2.:1.);
 lastNeutral=ns;lastCut=nt;lastY=y;
 if(!force&&U()>=lastA)return 0;
 legalcoin[1]++;
 if(!sphere_())return 0;
 for(int i=0;i<nvs;i++){
  int v=vs[i],l=val[v];if(on[v]==3&&l)return 0;
  int wv=WW(x,v);if(on[v]&1){setp(x,v,l);pw[np-1]=wv;}
  if(on[v]&2){setp(y,v,l);pw[np-1]=wv;}
 }
 setp(x,y,1);
 for(int i=0;i<nt;i++){
  nw[nn_][0]=x;nw[nn_][1]=y;memcpy(nw[nn_]+2,cut[i],12);nn_++;
 }
 gmode=1;gvertex=x;int yes=doit(1.);gmode=0;if(!yes)return 0;
 for(int j=0;j<nv;j++)if(vfre[j]==y){vfre[j]=vfre[--nv];splitn++;return 1;}
 exit(40);
}

static int merge_(int x,int force){ PROF(30);
 if(!sn[x]||sn[x]>=CAP)return 0;
 int y=only(x,1);if(y<0||sn[y]>=CAP||only(y,-1)!=x)return 0;
 int ns=0;
 for(int side=0;side<=1;side++){
  int u=side?y:x,v=side?x:y;
  for(int i=0;i<sn[u];i++){
   int c=st[u][i],both=has(c,v);if(both&&side)continue;
   if(no>=CAP)return 0;
   memcpy(old_[no++],C[c],20);
   if(both){
    int a=0;for(int j=0;j<5;j++){
     int h=C[c][j];if(h==x||h==y)continue;
     if(raw(x,h)||raw(y,h))return 0;
     cut[nt][a++]=h;
    }
    for(int j=0;j<3;j++)if(raw(cut[nt][j],cut[nt][(j+1)%3]))return 0;
    nt++;continue;
   }
   int sign=0;
   for(int j=0;j<5;j++){
    int h=C[c][j];nw[nn_][j]=h==y?x:h;
    if(h==u)continue;
    int l=raw(u,h);
    if(!remember(h,l,side?2:1))return 0;
    if(l)sign=l;
   }
   if(!sign)ns|=side?2:1;else if(sign!=(side?1:-1))return 0;
   nn_++;
  }
 }
 if(ns==3||!nn_||nt<4||!link_ok(x,y)||!sphere_())return 0;
 for(int i=0;i<nvs;i++){int v_=vs[i];setp(x,v_,val[v_]);pw[np-1]=adj(x,v_)?WW(x,v_):WW(x,y)+WW(y,v_);}
 lastA=dW(-1,-nt)*(nn_/(double)sn[x])*(N4/(double)(N4-nt))*(ns?.5:1.);
 lastY=y;lastNeutral=ns;lastCut=nt;
 if(!force&&U()>=lastA)return 0;
 legalcoin[0]++;
 
 gmode=-1;gvertex=x;int yes=doit(1.);gmode=0;if(!yes)return 0;
 vfre[nv++]=y;mergen++;return 1;
}
static int tent_step(void){ PROF(19);
 reset_();int x=C[alive[RI(N4)]][RI(5)],split=RI(2);attempt[split]++;
 int accepted=split?(nv&&split_(x,vfre[RI(nv)],RI(2)?1:-1,0)):merge_(x,0);
 np=0;return accepted;
}

#include "../Local time trades/checked_meas.h"
#include <time.h>

#define EL ((double)(clock()-t0)/CLOCKS_PER_SEC)
static int RATE=12;static inline int any(){return RATE&&RI(RATE)==0?tent_step():step();}
int main(int a,char**v){int nt=atoi(v[1]),p=atoi(v[2]);TG=atoi(v[3]);double secs=atof(v[4]);s_[0]^=atol(v[5])*0x9e3779b97f4a7c15ULL;K0=atof(v[6]);double pre=atof(v[7]);RATE=atoi(v[9]);int parts=a>10?atoi(v[10]):8;FIX=a>11?atoi(v[11]):0;EPS=.0005;for(int i=0;i<99;i++)R();init();if(FIX&&(FIX!=nt||nt<3||nt>=4095))return 92;seed(nt,p);if(FIX&&!has_loop())return 93;
 clock_t t0=clock();if(pre>0){double k=K0;K0=3.2;K4=1.1;while(EL<pre)for(int i=0;i<TG;i++)step();K0=k;t0=clock();}K4=.8;
 printf("== steps %d %s target %d K0 %.2f splitting %s\n",nt,pre>0?"HIGH":p?"EVEN":"LOW",TG,K0,RATE?"on":"off");long sw=0;for(int q=1;q<=parts;q++){while(EL<secs*q/parts){for(int i=0;i<TG;i++)any();sw++;}prof(sw);}
 printf("   refused to keep the round trip: splits %ld merges %ld, new witness loops %ld\n",ub,um,found_);printf("   splits %lld of %lld, merges %lld of %lld\n",splitn,attempt[1],mergen,attempt[0]);printf("ordinary refused short %ld long %ld, cached witness %d\n",otherShort,otherLong,FIX?wit_ok():0);dump(v[8]);return 0;}
