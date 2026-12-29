#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u64;
static u64 s_[4]={1,2,3,4};static inline u64 rl(u64 x,int k){return x<<k|x>>(64-k);}static inline u64 R(){u64 r=rl(s_[1]*5,7)*9,t=s_[1]<<17;s_[2]^=s_[0];s_[3]^=s_[1];s_[1]^=s_[2];s_[0]^=s_[3];s_[2]^=t;s_[3]=rl(s_[3],45);return r;}static inline double U(){return(R()>>11)*0x1p-53;}static inline int RI(int n){return (int)(U()*n);}
#define MC 200000
#define MV 30000
#define HB 22
static int C[MC][5],apos[MC],alive[MC],fre[MC],nfre,N4,N0;           // pieces
static int *st[MV],sn[MV],sc[MV],spos[MC][5];static int vfre[MV],nv;  // stars of points
static int plain=0,skip=0,CD=0;static double DEL=0;static long N41=0;
// face table: key -> count, xor of pieces, label (edges)
typedef struct{u64 k;int c;int x;int l;int w;}H;static H *T;static const u64 M=(1ull<<HB)-1;
static inline u64 hs(u64 k){k*=0x9e3779b97f4a7c15ULL;return(k^(k>>29))*0xbf58476d1ce4e5b9ULL>>(64-HB);}
static H*fnd(u64 k){u64 i=hs(k);while(T[i].k&&T[i].k!=k)i=(i+1)&M;return T[i].k?&T[i]:0;}
static H*ins(u64 k){u64 i=hs(k);while(T[i].k&&T[i].k!=k)i=(i+1)&M;if(!T[i].k){T[i].k=k;T[i].c=T[i].x=0;T[i].l=0;T[i].w=0;}return&T[i];}
static void era(H*h){u64 i=h-T,j=i;for(;;){j=(j+1)&M;if(!T[j].k)break;u64 k=hs(T[j].k);if((j>i&&(k<=i||k>j))||(j<i&&(k<=i&&k>j))){T[i]=T[j];i=j;}}T[i].k=0;}
static void srt(int*a,int n){for(int i=1;i<n;i++){int v=a[i],j=i;while(j&&a[j-1]>v){a[j]=a[j-1];j--;}a[j]=v;}}
static u64 key(const int*a,int n){int b[4];memcpy(b,a,4*n);srt(b,n);u64 k=0;for(int i=0;i<n;i++)k=k<<15|(u64)(b[i]+1);return k;}
// labels: d(u,v)=+1 v is later than u, -1 earlier, 0 space-like. pending labels first
// With n<=40, the largest moved patch is a k=3 star after splitting:
 // 6+5n<=206 distinct edges. The k=2 bound is 8+3n<=128. See AUDIT.md.
 #define ROLLBACK_EDGES 256
 static int pe[ROLLBACK_EDGES][3],np;static inline int raw(int u,int v){int a[2]={u,v};H*h=fnd(key(a,2));if(!h)return 9;return u<v?h->l:-h->l;}
static inline int d(int u,int v){for(int i=0;i<np;i++){if(pe[i][0]==u&&pe[i][1]==v)return pe[i][2];if(pe[i][0]==v&&pe[i][1]==u)return-pe[i][2];}return raw(u,v);}
static int pw[ROLLBACK_EDGES];static inline int WW(int u,int v){int a[2]={u,v};H*h=fnd(key(a,2));return !h?0:u<v?h->w:-h->w;}
static int adj(int u,int v){int a[2]={u,v};return fnd(key(a,2))!=0;}
static void addc(const int*v){int c=fre[--nfre];memcpy(C[c],v,20);apos[c]=N4;alive[N4++]=c;for(int i=0;i<5;i++){int x=v[i];if(sn[x]==sc[x]){sc[x]=sc[x]?2*sc[x]:16;st[x]=realloc(st[x],4*sc[x]);}if(!sn[x])N0++;spos[c][i]=sn[x];st[x][sn[x]++]=c;}
 for(int m=1;m<32;m++){int k=__builtin_popcount(m);if(k<2||k>4)continue;int a[4],n=0;for(int i=0;i<5;i++)if(m>>i&1)a[n++]=v[i];H*h=ins(key(a,k));if(k==2&&!h->c){int x=a[0]<a[1]?a[0]:a[1],y=a[0]+a[1]-x;for(int i=0;i<np;i++){if(pe[i][0]==x&&pe[i][1]==y){h->l=pe[i][2];h->w=pw[i];}if(pe[i][0]==y&&pe[i][1]==x){h->l=-pe[i][2];h->w=-pw[i];}}}h->c++;h->x^=c;}}
static void delc(int c){int*v=C[c];for(int m=1;m<32;m++){int k=__builtin_popcount(m);if(k<2||k>4)continue;int a[4],n=0;for(int i=0;i<5;i++)if(m>>i&1)a[n++]=v[i];H*h=fnd(key(a,k));h->x^=c;if(!--h->c)era(h);}
 for(int i=0;i<5;i++){int x=v[i],p=spos[c][i],l=st[x][--sn[x]];st[x][p]=l;for(int j=0;j<5;j++)if(C[l][j]==x)spos[l][j]=p;if(!sn[x])N0--;}
 int l=alive[--N4];alive[apos[c]]=l;apos[l]=apos[c];fre[nfre++]=c;}
static inline int has(int c,int v){for(int i=0;i<5;i++)if(C[c][i]==v)return 1;return 0;}
static int star(const int*f,int k,int*o,int mx){int b=f[0];for(int i=1;i<k;i++)if(sn[f[i]]<sn[b])b=f[i];int n=0;for(int i=0;i<sn[b];i++){int c=st[b][i],ok=1;for(int j=0;j<k&&ok;j++)ok=has(c,f[j]);if(ok){if(n>=mx)return mx+1;o[n++]=c;}}return n;}
// signs in a piece: +1 later end, -1 earlier end, 0. returns 0 if not one of the six types
static int signs(const int*v,int*g){int L[5][5],any=0;for(int i=0;i<5;i++)g[i]=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){int q=d(v[i],v[j]);if(q==9)return 0;L[i][j]=q;L[j][i]=-q;if(q){any=1;int gi=-q,gj=q;if((g[i]&&g[i]!=gi)||(g[j]&&g[j]!=gj))return 0;g[i]=gi;g[j]=gj;}}if(!any)return 0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)if(g[i]*g[j]<0&&!L[i][j])return 0;if(CD){int z=0;for(int i=0;i<5;i++){if(!g[i])return 0;z+=g[i];}return z==3||z==-3?2:1;}return 1;}
static int col[MV],uf[MV];static unsigned int lst[MV],stp=0;static int fd(int x){while(uf[x]!=x)x=uf[x]=uf[uf[x]];return x;}
static u64*eh;static unsigned int*es_,estp=0;
static int cone(const int*f,int k){ // f all space-like. one past, one future, one space region
 static int o[MC];int n;if(k==1){n=sn[f[0]];memcpy(o,st[f[0]],4*n);}else n=star(f,k,o,MC-2);if(!n)return 1;if(++stp==0){memset(lst,0,sizeof lst);stp=1;}int nl=0,cr=0,cnt[3]={0};if(++estp==0){memset(es_,0,(1<<20)*sizeof(*es_));estp=1;}int Vp=0,Vm=0,Ep=0,Em=0,Fp=0,Fm=0;
 for(int i=0;i<n;i++){int w[4],m=0,cc[4];for(int j=0;j<5;j++){int v=C[o[i]][j],in=0;for(int a=0;a<k;a++)in|=f[a]==v;if(in)continue;if(lst[v]!=stp){lst[v]=stp;uf[v]=v;int q=0;for(int a=0;a<k&&!q;a++)q=d(f[a],v);col[v]=q;cnt[q+1]++;nl++;}cc[m]=col[v];w[m++]=v;}
  for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){if(cc[a]==cc[b]){int x=fd(w[a]),y=fd(w[b]);if(x!=y){uf[x]=y;cnt[cc[a]+1]--;}}else{if(cc[a]*cc[b])return 0;cr++;
    if(k==1){int s=cc[a]+cc[b];u64 e=w[a]<w[b]?(u64)w[a]<<20|w[b]:(u64)w[b]<<20|w[a];u64 h=(e*0x9e3779b97f4a7c15ULL)>>44;while(es_[h]==estp&&eh[h]!=e)h=(h+1)&0xfffff;if(es_[h]!=estp){es_[h]=estp;eh[h]=e;if(s>0)Vp++;else Vm++;}}}}
  if(k==1){for(int a=0;a<4;a++){int s=0,z=0;for(int b=0;b<4;b++)if(b!=a){s+=cc[b];z+=cc[b]!=0;}if(z&&z<3){if(s>0)Ep++;else Em++;}}int s=0,z=0;for(int b=0;b<4;b++){s+=cc[b];z+=cc[b]!=0;}if(z&&z<4){if(s>0)Fp++;else Fm++;}}}
 if(cnt[0]!=1||cnt[2]!=1)return 0;if(k==3)return cr==4;if(cnt[1]!=1)return 0;if(k==1)return Vp-Ep/2+Fp==2&&Vm-Em/2+Fm==2;return 1;}
static long why[8];
static int okw(const int*w,int c1){ // wall w (4 points): opposite sides if space-like
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(d(w[i],w[j]))return 1;H*h=fnd(key(w,4));if(h->c!=2)return 0;int c2=h->x^c1,s=0;for(int z=0;z<2;z++){int c=z?c2:c1,g=0;for(int i=0;i<5;i++){int v=C[c][i];if(v!=w[0]&&v!=w[1]&&v!=w[2]&&v!=w[3])for(int j=0;j<4&&!g;j++)g=d(w[j],v);}if(!g)return 0;s+=g;}return s==0;}
static int touched(int(*A)[5],int na){ // all faces of the listed pieces that still exist
 static u64 seen[4096];int ns=0;
 for(int k=4;k>=1;k--)for(int i=0;i<na;i++)for(int m=1;m<32;m++){if(__builtin_popcount(m)!=k)continue;int a[4],n=0;for(int j=0;j<5;j++)if(m>>j&1)a[n++]=A[i][j];u64 q=key(a,k);int dup=0;for(int z=0;z<ns&&!dup;z++)dup=seen[z]==q;if(dup)continue;if(ns<4096)seen[ns++]=q;
   if(k==1){if(!sn[a[0]])continue;if(!cone(a,1)){why[1]++;return 0;}continue;}H*h=fnd(q);if(!h)continue;
   if(k==4){if(h->c!=2){printf("wall count %d\n",h->c);exit(1);}int c=-1;for(int z=0;z<sn[a[0]];z++){int x=st[a[0]][z];if(has(x,a[1])&&has(x,a[2])&&has(x,a[3])){c=x;break;}}if(!okw(a,c)){why[4]++;return 0;}continue;}
   int s=1;for(int x=0;x<k&&s;x++)for(int y=x+1;y<k;y++)if(d(a[x],a[y]))s=0;if(s&&!cone(a,k)){why[k]++;return 0;}}
 return 1;}
static int old_[400][5],nw[400][5],no,nn_;static long tr[16],ac[16];
static double K0,K4,EPS;static int TG,MAXV=1<<30,MAXN=1<<30;
static double dW(int dn0,int dn4){if(N4+dn4>MAXN)return 0;double a=N4-TG,b=N4+dn4-TG;return exp(K0*dn0-K4*dn4-EPS*(b*b-a*a));}
// swap old for new pieces, test, undo if bad
static int hook=0;static int doit(double acc){if(N4+nn_-no>MC)return 0;int g[5];int n41=0;double u=U();if(!CD&&u>=acc)return 0;if(!plain)for(int i=0;i<nn_;i++){int q=signs(nw[i],g);if(!q){why[5]++;return 0;}n41+=q==2;}
 if(CD){int k=np;np=0;for(int i=0;i<no;i++)n41-=signs(old_[i],g)==2;np=k;if(u>=acc*exp(-DEL*(n41+nn_-no)))return 0;}
 int oe[ROLLBACK_EDGES][3],ow[ROLLBACK_EDGES],noe=0,cs[400];
 for(int i=0;i<no;i++){for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){int u=old_[i][a],v=old_[i][b],dup=0;for(int z=0;z<noe;z++)dup|=oe[z][0]==u&&oe[z][1]==v||oe[z][0]==v&&oe[z][1]==u;if(!dup&&noe<ROLLBACK_EDGES){oe[noe][0]=u;oe[noe][1]=v;ow[noe]=WW(u,v);oe[noe++][2]=raw(u,v);}else if(!dup)return 0;}int n=star(old_[i],5,cs,4);if(n!=1){printf("old piece %d\n",n);exit(1);}}
 for(int i=0;i<no;i++){star(old_[i],5,cs,4);delc(cs[0]);}for(int i=0;i<nn_;i++)addc(nw[i]);np=0;
 int ok=1;if(!plain){static int A[800][5];memcpy(A,old_,20*no);memcpy(A+no,nw,20*nn_);ok=touched(A,no+nn_);}
 if(!ok){for(int i=0;i<nn_;i++){star(nw[i],5,cs,4);delc(cs[0]);}np=noe;memcpy(pe,oe,sizeof(int)*3*noe);memcpy(pw,ow,sizeof(int)*noe);for(int i=0;i<no;i++)addc(old_[i]);np=0;}
 if(ok&&CD)N41+=n41;return ok;}
static void setp(int u,int v,int l){pw[np]=0;pe[np][0]=u;pe[np][1]=v;pe[np++][2]=l;}
// odds that the label rule gives labels lab[] (from new point m to pts[]) for face F (first k of pts)
static double qlab(const int*pts,int n,int k,const int*lab){if(plain)return 1;double q=0,tw=k==2&&d(pts[0],pts[1])?.45:.9;
 for(int w=0;w<k;w++){int ok=lab[w]==0;for(int i=0;i<n&&ok;i++)if(i!=w)ok=lab[i]==d(pts[w],pts[i]);q+=ok*tw/k;}
 if(k==2){int t=d(pts[0],pts[1]);if(t){int ok=lab[0]==-t&&lab[1]==t;for(int i=2;i<n&&ok;i++)ok=lab[i]==0;q+=ok*.45;}}
 return q+.1*pow(3,-n);}
static int cmpc[8];
static int VLs[3];static int nval(int (*c)[5],int n,int u,int v){if(plain){VLs[0]=0;return 1;}int g[5],m=0;for(int L=-1;L<=1;L++){int ok=1;pe[0][0]=u;pe[0][1]=v;pe[0][2]=L;np=1;for(int i=0;i<n&&ok;i++)ok=signs(c[i],g);if(ok)VLs[m++]=L;}np=0;return m;}
static int m46(int c,int*p){int o[64];static long dummy;
 if(R()&1){tr[1]++;int n=star(p,3,o,5);if(n!=4||d(p[0],p[1])||d(p[1],p[2])||d(p[0],p[2]))return 0;int S_[4],ns=0,T_[4],ntt=0;for(int i=0;i<4;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1]||v==p[2])continue;int t=d(p[0],v)!=0,f=0;for(int z=0;z<ns;z++)f|=S_[z]==v;for(int z=0;z<ntt;z++)f|=T_[z]==v;if(f)continue;if(t){if(ntt==2)return 0;T_[ntt++]=v;}else{if(ns==2)return 0;S_[ns++]=v;}}
  if(ns!=2||ntt!=2||adj(S_[0],S_[1]))return 0;for(int i=0;i<4;i++){if(has(o[i],S_[0])==has(o[i],S_[1]))return 0;memcpy(old_[no++],C[o[i]],20);}
  for(int g=0;g<3;g++)for(int h=0;h<2;h++){int e=0;for(int j=0;j<3;j++)if(j!=g)nw[nn_][e++]=p[j];nw[nn_][2]=S_[0];nw[nn_][3]=S_[1];nw[nn_][4]=T_[h];nn_++;}setp(S_[0],S_[1],0);pw[np-1]=WW(S_[0],p[0])+WW(p[0],S_[1]);
  double a=dW(0,2)*N4/(N4+2.);if(doit(a)){ac[1]++;return 1;}return 0;}
 tr[0]++;int n=star(p,2,o,7);if(n!=6||d(p[0],p[1]))return 0;int A[3],na=0,T_[2],ntt=0;for(int i=0;i<6;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1])continue;int t=d(p[0],v)!=0,f=0;for(int z=0;z<na;z++)f|=A[z]==v;for(int z=0;z<ntt;z++)f|=T_[z]==v;if(f)continue;if(t){if(ntt==2)return 0;T_[ntt++]=v;}else{if(na==3)return 0;A[na++]=v;}}
 if(na!=3||ntt!=2||fnd(key(A,3)))return 0;for(int i=0;i<6;i++){if(has(o[i],T_[0])==has(o[i],T_[1]))return 0;memcpy(old_[no++],C[o[i]],20);}for(int g=0;g<2;g++)for(int h=0;h<2;h++){memcpy(nw[nn_],A,12);nw[nn_][3]=p[g];nw[nn_][4]=T_[h];nn_++;}
 double a=dW(0,-2)*N4/(N4-2.);if(doit(a)){ac[0]++;return 1;}return 0;}
static int propose_step(){np=0;no=nn_=0;double um=U()*(plain?.98:1);int mv=um<.38?0:um<.54?3:um<.70?4:um<(CD?.84:.98)?5:um<.98?7:6,c=alive[RI(N4)],p[5],o[64];memcpy(p,C[c],20);for(int i=4;i>0;i--){int j=RI(i+1),t=p[i];p[i]=p[j];p[j]=t;}
 if(mv<4&&mv<2+0*mv){}
 if(mv<=2){ // put a point in face F of k points (mv 0,1), take it out (mv 2 handled below)
 }
 if(CD){double w=U();mv=w<.35?7:w<.70?0:w<.78?3:w<.86?4:5;if(mv==7||mv==0){int g[5];if(signs(C[c],g)!=2)return 0;int z=0;for(int j=0;j<5;j++)z+=g[j];int e=0,ap=-1;for(int j=0;j<5;j++)if((z>0)==(g[j]>0))p[e++]=C[c][j];else ap=C[c][j];for(int i=3;i>0;i--){int j=RI(i+1),t=p[i];p[i]=p[j];p[j]=t;}p[4]=ap;}}
 if(mv==7)return m46(c,p);int kind=mv<3?0:mv==3?1:mv==4?2:mv==5?3:4;if(skip>>kind&1)return 0;
 if(kind==0){double uk=U();int k=uk<.33?2:uk<.66?3:uk<.98?4:5,in=R()&1;if(CD)k=4;
  if(in){tr[k]++;if(!nv)return 0;int n=star(p,k,o,40);if(n>40)return 0;if(N0>=MAXV)return 0;int m;do m=vfre[RI(nv)];while(0);
   int pts[64],np_=k;memcpy(pts,p,4*k);for(int i=0;i<n;i++)for(int j=0;j<5;j++){int v=C[o[i]][j],s=0;for(int z=0;z<np_;z++)s|=pts[z]==v;if(!s)pts[np_++]=v;}
   int lab[64];if(plain)memset(lab,0,sizeof lab);else{double u=CD?0:U(),tw=k==2&&d(p[0],p[1])?.45:.9;if(u<tw){int w=RI(k);for(int i=0;i<np_;i++)lab[i]=i==w?0:d(pts[w],pts[i]);for(int i=0;i<np_;i++)if(lab[i]==9)return 0;}else if(u<.9){int t=k==2?d(p[0],p[1]):0;if(!t)return 0;for(int i=0;i<np_;i++)lab[i]=0;lab[0]=-t;lab[1]=t;}else for(int i=0;i<np_;i++)lab[i]=RI(3)-1;}
   double q=qlab(pts,np_,k,lab);if(CD)q=1;int nF=1;if(k==2&&!plain){static int cc[64][5];for(int i=0;i<n;i++)memcpy(cc[i],C[o[i]],20);nF=nval(cc,n,p[0],p[1]);if(!nF){printf("nF");exit(1);}}for(int i=0;i<n;i++){memcpy(old_[no++],C[o[i]],20);for(int z=0;z<k;z++){for(int j=0;j<5;j++)nw[nn_][j]=C[o[i]][j]==p[z]?m:C[o[i]][j];nn_++;}}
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
  q=qlab(pts,np_,k,lab);if(plain)q=1;if(CD){if(q<.5)return 0;q=1;}for(int i=0;i<sn[m];i++)memcpy(old_[no++],C[st[m][i]],20);for(int i=0;i<nl;i++){memcpy(nw[nn_],F,4*k);for(int j=0;j<5-k;j++)nw[nn_][k+j]=ls[i][j];nn_++;}
  int dn=-(k-1)*n;double a=dW(-1,dn)*N4/(N4+dn)*q/ql;(void)nc;if(doit(a)){ac[k+5]++;vfre[nv++]=m;return 1;}return 0;}
 if(kind==1){tr[11]++;int w[4];memcpy(w,p,16);H*h=fnd(key(w,4));int c2=h->x^c,x=p[4],y=-1;for(int j=0;j<5;j++){int q=C[c2][j];if(q!=w[0]&&q!=w[1]&&q!=w[2]&&q!=w[3])y=q;}if(adj(x,y))return 0;memcpy(old_[0],C[c],20);memcpy(old_[1],C[c2],20);no=2;for(int g=0;g<4;g++){int e=0;for(int j=0;j<4;j++)if(j!=g)nw[g][e++]=w[j];nw[g][3]=x;nw[g][4]=y;}nn_=4;int nL=nval(nw,4,x,y);if(!nL)return 0;int l=VLs[RI(nL)];setp(x,y,l);pw[np-1]=WW(x,w[0])+WW(w[0],y);
  double a=dW(0,2)*(4./(N4+2)/10)/(2./N4/5/nL);if(doit(a)){ac[11]++;return 1;}return 0;}
 if(kind==2){tr[12]++;int n=star(p,2,o,4);if(n!=4)return 0;int L[4],nl=0;for(int i=0;i<4;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1])continue;int s=0;for(int z=0;z<nl;z++)s|=L[z]==v;if(!s){if(nl==4)return 0;L[nl++]=v;}}if(nl!=4||fnd(key(L,4)))return 0;for(int i=0;i<4;i++)memcpy(old_[no++],C[o[i]],20);for(int i=0;i<2;i++){memcpy(nw[i],L,16);nw[i][4]=p[i];}nn_=2;
  int nL=nval(old_,4,p[0],p[1]);double a=dW(0,-2)*(2./(N4-2)/5/nL)/(4./N4/10);if(doit(a)){ac[12]++;return 1;}return 0;}
 if(kind==3){tr[13]++;int n=star(p,3,o,3);if(n!=3)return 0;int L[3],nl=0;for(int i=0;i<3;i++)for(int j=0;j<5;j++){int v=C[o[i]][j];if(v==p[0]||v==p[1]||v==p[2])continue;int s=0;for(int z=0;z<nl;z++)s|=L[z]==v;if(!s){if(nl==3)return 0;L[nl++]=v;}}if(nl!=3||fnd(key(L,3)))return 0;for(int i=0;i<3;i++)memcpy(old_[no++],C[o[i]],20);for(int i=0;i<3;i++){memcpy(nw[i],L,12);nw[i][3]=p[i];nw[i][4]=p[(i+1)%3];}nn_=3;if(doit(1)){ac[13]++;return 1;}return 0;}
 tr[14]++;if(hook)return 0;int n=star(p,2,o,60);if(n>60)return 0;int l=d(p[0],p[1]),l2=(l+2+RI(2))%3-1;setp(p[0],p[1],l2);int g[5];for(int i=0;i<n;i++)if(!signs(C[o[i]],g)){why[5]++;np=0;return 0;}np=0;H*h=fnd(key(p,2));int sv=h->l;h->l=p[0]<p[1]?l2:-l2;static int A[64][5];for(int i=0;i<n;i++)memcpy(A[i],C[o[i]],20);if(touched(A,n)){ac[14]++;return 1;}h=fnd(key(p,2));h->l=sv;return 0;}
static int step(void){int accepted=propose_step();np=0;return accepted;}
static void init(){T=calloc(M+1,sizeof(H));eh=malloc(8<<20);es_=calloc(1<<20,4);nfre=0;for(int i=MC-1;i>=0;i--)fre[nfre++]=i;}

static void prod(int nt,int S3[][4],int n3,int nv3){for(int t=0;t<nt;t++)for(int o=0;o<n3;o++)for(int i=0;i<4;i++){int v[5],tt[5],e=0;for(int j=0;j<=i;j++){tt[e]=t;v[e++]=nv3*t+S3[o][j];}for(int j=i;j<4;j++){tt[e]=t+1;v[e++]=nv3*((t+1)%nt)+S3[o][j];}np=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){setp(v[a],v[b],tt[a]==tt[b]?0:1);pw[np-1]=(tt[a]<nt&&tt[b]==nt);}addc(v);np=0;}nv=0;for(int i=MV-1;i>=nv3*nt;i--)vfre[nv++]=i;}
static int S3[4000][4];
static void seed(int nt,int p){int n=0;if(!p){for(int o=0;o<5;o++){int e=0;for(int i=0;i<5;i++)if(i!=o)S3[n][e++]=i;n++;}prod(nt,S3,5,5);return;}
 for(int i=0;i<p;i++)for(int j=0;j<p;j++){int a[4]={i,(i+1)%p,p+j,p+(j+1)%p};srt(a,4);memcpy(S3[n++],a,16);}prod(nt,S3,n,2*p);}
static void dump(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<N4;i++){int*v=C[alive[i]];fprintf(f,"%d %d %d %d %d",v[0],v[1],v[2],v[3],v[4]);for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)fprintf(f," %d",d(v[a],v[b]));fprintf(f,"\n");}fclose(f);}
#include <time.h>
#define EL ((double)(clock()-t0)/CLOCKS_PER_SEC)
static int tt[MV];static double w1,w2,bs,ps,ns_;static int m1,m2;static double acc_[400];static int nacc=0;
static int slices(int nt,double*V){static int seen[MV],k=0,q[MV];k++;int h=0,e=0,v0=C[alive[0]][0];tt[v0]=0;seen[v0]=k;q[e++]=v0;while(h<e){int u=q[h++];for(int i=0;i<sn[u];i++)for(int j=0;j<5;j++){int v=C[st[u][i]][j];if(v==u)continue;int t=((tt[u]+d(u,v))%nt+nt)%nt;if(seen[v]!=k){seen[v]=k;tt[v]=t;q[e++]=v;}else if(tt[v]!=t)return 0;}}
 for(int i=0;i<nt;i++)V[i]=0;for(int i=0;i<N4;i++){int*w=C[alive[i]],g[5];if(signs(w,g)==2){int z=0;for(int j=0;j<5;j++)z+=g[j];for(int j=0;j<5;j++)if((z>0)==(g[j]>0)){V[tt[w[j]]]+=.5;break;}}}return 1;}
int main(int a,char**v){int nt=atoi(v[1]),p=atoi(v[2]);TG=atoi(v[3]);double secs=atof(v[4]);s_[0]^=atol(v[5])*0x9e3779b97f4a7c15ULL;double k0=atof(v[6]);DEL=atof(v[7]);K0=k0+6*DEL;EPS=.0005;for(int i=0;i<99;i++)R();init();CD=1;seed(nt,p);K4=atof(v[8]);
 clock_t t0=clock();printf("== k0 %.3f Delta %.2f steps %d pieces %d (start %s) target %d\n",k0,DEL,nt,N4,p?"even":"thin",TG);double V[400];long sw=0;double nx=0;int bad=0;double av=N4;
 while(EL<secs){double s=0;for(int i=0;i<TG;i++){step();s+=N4;}sw++;if(EL<secs*.6)K4+=.0004*(s/TG-TG)*.05*2;
  if(EL>secs*.5&&sw%5==0){bad+=!slices(nt,V);double x=0,y=0;for(int i=0;i<nt;i++){x+=V[i]*cos(2*M_PI*i/nt);y+=V[i]*sin(2*M_PI*i/nt);}int c=(int)floor(atan2(y,x)/(2*M_PI)*nt+.5);for(int i=0;i<nt;i++)acc_[i]+=V[((c+i-nt/2)%nt+nt)%nt];nacc++;double A1=0,A2=0;for(int i=0;i<nt;i++){A1+=V[i]-5;A2+=(V[i]-5)*(V[i]-5);}int mx=0;for(int i=0;i<MV;i++)if(sn[i]>mx)mx=sn[i];if(EL<secs*.83){w1+=A1*A1/A2;m1++;}else{w2+=A1*A1/A2;m2++;}bs+=(double)mx/N4;ps+=N0;ns_+=N4;}
  if(EL>nx){nx+=secs/6;int ok=slices(nt,V);printf("%3.0fs sweep %ld N4 %d N41 %.2f points %d k4 %.3f slices %s | N3:",EL,sw,N4,0.,N0,K4,ok?"ok":"BROKEN");for(int i=0;i<nt;i++)printf(" %.0f",V[i]);printf("\n");fflush(stdout);}}
 printf("AVERAGE of %d, centred:",nacc);for(int i=0;i<nt;i++)printf(" %.1f",acc_[i]/nacc);printf("  broken %d\n",bad);long A=0,B=0;for(int i=0;i<16;i++){A+=ac[i];B+=tr[i];}printf("WIDTH %.2f then %.2f | pieces %.0f points %.0f busiest %.3f\n",w1/m1,w2/m2,ns_/nacc,ps/nacc,bs/nacc);printf("accepted %.3f; 4-6 %ld 6-4 %ld in-cell %ld out-cell %ld 2-4 %ld 3-3 %ld | tries %ld\n",(double)A/B,ac[1],ac[0],ac[4],ac[9],ac[11],ac[13],B);return 0;}
