#include <time.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 4000
static int n,nb[NM][4],va[NM][4];static unsigned char gg[NM][4],pa[NM][4],P[12][4],PI[12][4],tri[24][3],cd[4][4][4];static int al[4][4][3];
static const int M[4][4]={{0,4,5,6},{4,0,7,8},{5,7,0,9},{6,8,9,0}};
static void tables(){int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;int p[4]={a,b,c,d},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;for(int i=0;i<4;i++){P[k][i]=p[i];PI[k][p[i]]=i;}k++;}
  int c[4][4]={{0}};for(int g=0;g<12;g++)for(int p=0;p<4;p++)al[p][P[g][p]][c[p][P[g][p]]++]=g;
  k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int l=0;l<4;l++){if(a==b||a==l||b==l)continue;tri[k][0]=a;tri[k][1]=b;tri[k][2]=l;cd[a][b][l]=k++;}}
static inline int step(int s){int code=s%24,c=s/24,in=tri[code][0],pv=tri[code][1],l=tri[code][2],r=6-in-pv-l;
  if(c<n){const unsigned char*G=P[gg[c][r]];return (n+nb[c][r])*24+cd[G[r]][G[in]][G[l]];}
  c-=n;int a=va[c][r],p=pa[c][r];const unsigned char*G=PI[gg[a][p]];return a*24+cd[p][G[in]][G[l]];}
typedef struct{int V,E;int vid[20*NM],lid[48*NM],ln[48*NM];}Geo;static Geo A,B,*cur=&A,*nxt=&B;static int len[48*NM];
static int fnd(int*f,int a){while(f[a]!=a){f[a]=f[f[a]];a=f[a];}return a;}
static void geo(Geo*g){int*f=g->vid;for(int i=0;i<20*n;i++)f[i]=i;for(int a=0;a<n;a++)for(int r=0;r<4;r++){const unsigned char*G=P[gg[a][r]];int b=n+nb[a][r],q=G[r];for(int i=0;i<4;i++){if(i==r)continue;f[fnd(f,10*a+i)]=fnd(f,10*b+M[q][G[i]]);f[fnd(f,10*a+M[r][i])]=fnd(f,10*b+G[i]);}}
  g->V=0;for(int i=0;i<20*n;i++){int r=fnd(f,i);if(r==i)g->V++;}for(int i=0;i<20*n;i++)f[i]=fnd(f,i);
  memset(g->lid,-1,sizeof(int)*48*n);int c=0;for(int s0=0;s0<48*n;s0++){if(g->lid[s0]>=0)continue;int s=s0,l=0;do{g->lid[s]=c;s=step(s);l++;}while(s!=s0);g->ln[c]=l;len[c++]=l;}g->E=c/2;}
// hexagon at A port (a,r): six points, six segments
static void hex(Geo*g,int a,int r,int*v,int*e){int k=0,m=0;for(int i=0;i<4;i++)if(i!=r){v[k++]=g->vid[10*a+i];v[k++]=g->vid[10*a+M[r][i]];}
  for(int j=0;j<4;j++)for(int i=0;i<4;i++){if(i==j||i==r||j==r)continue;int l=6-i-j-r;int s1=g->lid[24*a+cd[i][j][l]],s2=g->lid[24*a+cd[r][j][l]];e[m++]=s1<s2?s1:s2;}
  // same loop can pass one hexagon twice: tell segments apart by their end points as well
  m=0;for(int j=0;j<4;j++)for(int i=0;i<4;i++){if(i==j||i==r||j==r)continue;(void)m;m++;}}
static double Q;
static int arc(Geo*g,int a,int r,int a2,int r2){Q=0;int v[6],e[6],w[6],h[6];hex(g,a,r,v,e);hex(g,a2,r2,w,h);for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(v[i]==v[j]||w[i]==w[j]||e[i]==e[j]||h[i]==h[j])return 0;
  int sv=0,se=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++){sv+=v[i]==w[j];if(e[i]==h[j]){se++;Q+=1./g->ln[e[i]];}}return se>=1&&se<6&&sv==se+1?se:0;}
static void setb(int a,int p,int b,int g){nb[a][p]=b;gg[a][p]=g;int q=P[g][p];va[b][q]=a;pa[b][q]=p;}
static int distinct(int a){for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(nb[a][i]==nb[a][j])return 0;return 1;}
static int tenpts(Geo*g){for(int c=0;c<2*n;c++)for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)if(g->vid[10*c+i]==g->vid[10*c+j])return 0;return 1;}
static long KN;static double Kk,Ks,Kl,K2;
#ifndef EV
#define EV 512
#endif
static int strict=0,HB=0;static long why[6];
static int tryswap(int a,int p,int a2,int p2,int k1,int k2,double lw){ // lw: ln weight per loop; returns 1 if done
  int b=nb[a][p],g=gg[a][p],b2=nb[a2][p2],g2=gg[a2][p2];if(a==a2||b==b2){why[0]++;return 0;}int q=P[g][p],q2=P[g2][p2];
  if(!arc(cur,a,p,a2,p2)){why[0]++;return 0;}
  double q0=Q;setb(a,p,b2,al[p][q2][k1]);setb(a2,p2,b,al[p2][q][k2]);int ok=distinct(a)&&distinct(a2);if(!ok)why[1]++;
  if(ok){geo(nxt);if(nxt->V!=nxt->E-2*n){ok=0;why[2]++;}else if(!arc(nxt,a,p,a2,p2)){ok=0;why[3]++;}else if(strict&&!tenpts(nxt)){ok=0;why[4]++;}
    else{double d=lw*(nxt->E-cur->E)+(HB?log(Q/q0):0);if(d<0&&U()>=exp(d)){ok=0;why[5]++;}}}
  if(!ok){setb(a,p,b,g);setb(a2,p2,b2,g2);return 0;}Geo*t=cur;cur=nxt;nxt=t;return 1;}
// ---- local version: cost does not depend on the size of the box
static int csz[128];static double mu=0;static double wp=0;static double psi(int H){double k=H/5.-2;return k*k;}static double pcost(int c){double s=0;for(int i=0;i<c;i++)s+=psi(csz[i]);return s;}
static int vs[20*NM],vl[20*NM],es[48*NM],el[48*NM],sv_=0,qv[20*NM];static int pin;static int VT,ET;
static int qv0[400000],qn_=0;static int localV(const int*sd,int ns){sv_++;int c=0;qn_=0;pin=0;static int cs[2*NM],ct=0;for(int z=0;z<ns;z++){if(vs[sd[z]]==sv_)continue;ct++;int h=0,e=0;int z0=c;qv[e++]=sd[z];vs[sd[z]]=sv_;vl[sd[z]]=c;while(h<e){int x=qv[h++],ce=x/10,k=x%10;if(cs[ce]==ct)pin=1;cs[ce]=ct;
    #define GO(y) {int Y=y;if(vs[Y]!=sv_){vs[Y]=sv_;vl[Y]=c;qv[e++]=Y;}}
    if(ce<n){if(k<4){for(int r=0;r<4;r++)if(r!=k){const unsigned char*G=P[gg[ce][r]];GO(10*(n+nb[ce][r])+M[G[r]][G[k]])}}
      else for(int r=0;r<4;r++)for(int i=0;i<4;i++)if(i!=r&&M[r][i]==k){const unsigned char*G=P[gg[ce][r]];GO(10*(n+nb[ce][r])+G[i])}}
    else{int b=ce-n;if(k<4){for(int q=0;q<4;q++)if(q!=k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GO(10*a+M[r][I[k]])}}
      else for(int q=0;q<4;q++)for(int i=0;i<4;i++)if(i!=q&&M[q][i]==k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GO(10*a+I[i])}}}
    csz[z0]=e;for(int i=0;i<e;i++)qv0[qn_++]=qv[i];c++;}return c;}
static int elen[256];static double phi(int l){return l==6?0:abs(l-6)/2.;}static double ecost(int c){double s=0;for(int i=0;i<c;i++)s+=phi(elen[i]);return s/2;}
static int localE(const int*sd,int ns){static int se=0;se++;int c=0;for(int z=0;z<ns;z++){if(es[sd[z]]==se)continue;int s=sd[z],l=0;do{es[s]=se;el[s]=c;s=step(s);l++;}while(s!=sd[z]);elen[c++]=l;}return c;}
static int seedsV(int*sd,int a,int r,int b,int q){int k=0;for(int i=0;i<4;i++){if(i!=r){sd[k++]=10*a+i;sd[k++]=10*a+M[r][i];}if(i!=q){sd[k++]=10*(n+b)+i;sd[k++]=10*(n+b)+M[q][i];}}return k;}
static int seedsE(int*sd,int a,int r,int b,int q){int k=0;for(int c=0;c<24;c++){if(tri[c][0]!=r&&tri[c][1]!=r&&tri[c][2]!=r)sd[k++]=24*a+c;if(tri[c][0]!=q&&tri[c][1]!=q&&tri[c][2]!=q)sd[k++]=24*(n+b)+c;}return k;}
static int larc(int a,int r,int a2,int r2){Q=0;int v[2][6],e[2][6],L[2][6];for(int t=0;t<2;t++){int A=t?a2:a,Rr=t?r2:r,k=0,m=0;for(int i=0;i<4;i++)if(i!=Rr){v[t][k++]=vl[10*A+i];v[t][k++]=vl[10*A+M[Rr][i]];}
    for(int j=0;j<4;j++)for(int i=0;i<4;i++){if(i==j||i==Rr||j==Rr)continue;int l=6-i-j-Rr,s1=24*A+cd[i][j][l];int b=nb[A][Rr];const unsigned char*G=P[gg[A][Rr]];
      // reverse direction of the same segment: the strand that leaves the partner cell through this face
      int s2=24*A+cd[Rr][j][l];int i1=el[s1];int y=s2;/* s2 leaves face i, having come in through Rr: find its label by stepping back through the B side */
      int q=G[Rr];int back=-1;for(int c=0;c<24;c++){if(tri[c][0]==q||tri[c][1]==q||tri[c][2]==q)continue;if(step(24*(n+b)+c)==s2){back=el[24*(n+b)+c];break;}}e[t][m]=i1<back?i1:back;L[t][m++]=elen[i1];(void)y;}}
  for(int t=0;t<2;t++)for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(v[t][i]==v[t][j]||e[t][i]==e[t][j])return 0;int sv=0,se=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++){sv+=v[0][i]==v[1][j];if(e[0][i]==e[1][j]){se++;Q+=1./(L[0][i]-1);}}return se>=1&&se<6&&sv==se+1?se:0;}
static double hub(double*mean2){static int ct[20*NM];memset(ct,0,sizeof(int)*20*n);int mx=0;double s2=0;for(int i=0;i<20*n;i++){int c=++ct[cur->vid[i]];if(c>mx)mx=c;}for(int i=0;i<20*n;i++)s2+=(double)ct[i]*ct[i];*mean2=s2/(20.*n);return mx/(20.*n);}
static double far(){static int d[2*NM],q[2*NM];double tot=0;int S=40;for(int k=0;k<S;k++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0,o=R(2*n);q[e++]=o;d[o]=0;while(h<e){int c=q[h++];for(int p=0;p<4;p++){int m=c<n?n+nb[c][p]:va[c-n][p];if(d[m]<0){d[m]=d[c]+1;q[e++]=m;}}}for(int i=0;i<2*n;i++)tot+=d[i];}return tot/S/(2*n);}

#include <vector>
#include <algorithm>
#include <map>
using namespace std;

// faces of the visited region whose six corners are all labelled; count pairs with the same six corners
static int fcor[4][6];static int pst[20*NM],pid_[20*NM],pq[20*NM],pcs=0;
static int pid(int y){if(pst[y]==pcs)return pid_[y];int h=0,e=0,mn=y;pq[e++]=y;pst[y]=pcs;while(h<e){int x=pq[h++],ce=x/10,k=x%10;if(x<mn)mn=x;
    #define GP(z) {int Y=z;if(pst[Y]!=pcs){pst[Y]=pcs;pq[e++]=Y;}}
    if(ce<n){if(k<4){for(int r=0;r<4;r++)if(r!=k){const unsigned char*G=P[gg[ce][r]];GP(10*(n+nb[ce][r])+M[G[r]][G[k]])}}else for(int r=0;r<4;r++)for(int i=0;i<4;i++)if(i!=r&&M[r][i]==k){const unsigned char*G=P[gg[ce][r]];GP(10*(n+nb[ce][r])+G[i])}}
    else{int b=ce-n;if(k<4){for(int q=0;q<4;q++)if(q!=k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GP(10*a+M[r][I[k]])}}else for(int q=0;q<4;q++)for(int i=0;i<4;i++)if(i!=q&&M[q][i]==k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GP(10*a+I[i])}}}
  for(int i=0;i<e;i++)pid_[pq[i]]=mn;return mn;}
static int twins(){static int mark_[4*NM],st=0;st++;pcs++;static pair<long long,long long> key[8192];int nk=0;for(int z=0;z<qn_;z++){int x=qv0[z],ce=x/10,k=x%10;for(int r=0;r<4;r++){int in=0;for(int j=0;j<6;j++)in|=fcor[r][j]==k;if(!in)continue;int a=ce,p=r;if(ce>=n){a=va[ce-n][r];p=pa[ce-n][r];}int f=4*a+p;if(mark_[f]==st)continue;mark_[f]=st;int L[6];for(int j=0;j<6;j++)L[j]=pid(10*a+fcor[p][j]);for(int i=1;i<6;i++){int t=L[i],j=i-1;while(j>=0&&L[j]>t){L[j+1]=L[j];j--;}L[j+1]=t;}long long K1=0,K2=0;for(int j=0;j<3;j++){K1=K1*1000000+L[j];K2=K2*1000000+L[j+3];}if(nk<8192)key[nk++]={K1,K2};}}
  int c=0;sort(key,key+nk);for(int i=0;i<nk;){int j=i;while(j<nk&&key[j]==key[i])j++;c+=(j-i)*(j-i-1)/2;i=j;}return c;}
static int alltwins(){map<vector<int>,int>M_;int c=0;for(int a=0;a<n;a++)for(int p=0;p<4;p++){vector<int>L(6);for(int j=0;j<6;j++)L[j]=cur->vid[10*a+fcor[p][j]];sort(L.begin(),L.end());c+=M_[L]++;}return c;}
static double eps,bb;static int TW;static double CT,PT,GEOF=.95;static long pr,ac;
static int swapmove(int a,int p,int a2,int p2,int N1,int N2){int b=nb[a][p],g=gg[a][p],b2=nb[a2][p2],g2=gg[a2][p2];if(a==a2||b==b2)return 0;int q=P[g][p],q2=P[g2][p2];
  for(int i=0;i<4;i++)if((i!=p&&nb[a][i]==b2)||(i!=p2&&nb[a2][i]==b))return 0;
  int S[48],T[48],m=seedsV(S,a,p,b,q);m+=seedsV(S+m,a2,p2,b2,q2);int t=seedsE(T,a,p,b,q);t+=seedsE(T+t,a2,p2,b2,q2);
  int e0=localE(T,t);double c0=ecost(e0);int v0=localV(S,m);double w0=pcost(v0);if(!larc(a,p,a2,p2))return 0;double q0=Q;int tw0=0,tw1=0;
  setb(a,p,b2,N1);setb(a2,p2,b,N2);int ok=1;int e1=localE(T,t);double c1=ecost(e1);int dE=(e1-e0)/2;double d=bb*dE-eps*(c1-c0);double u=U();if(d<-30){ok=0;}
  if(ok){int v1=localV(S,m);double w1=pcost(v1);d-=mu*(w1-w0);if(v1-v0!=dE||pin)ok=0;else if(!larc(a,p,a2,p2))ok=0;else{d+=log(Q/q0);if(wp>0&&!(d<-30)){tw1=twins();setb(a,p,b,g);setb(a2,p2,b2,g2);tw0=twins();setb(a,p,b2,N1);setb(a2,p2,b,N2);d-=wp*(tw1-tw0);}if(d<0&&u>=exp(d))ok=0;else{VT+=dE;ET+=dE;CT+=c1-c0;PT+=w1-w0;TW+=tw1-tw0;}}}
  if(!ok){setb(a,p,b,g);setb(a2,p2,b2,g2);return 0;}return 1;}
static void face(int s,int&a,int&r){int c=s/24,k=s%24;r=6-tri[k][0]-tri[k][1]-tri[k][2];a=c;if(c>=n){int b=c-n,q=r;a=va[b][q];r=pa[b][q];}}
static int idx(int*x){for(int k=0;k<12;k++)if(P[k][0]==x[0]&&P[k][1]==x[1]&&P[k][2]==x[2]&&P[k][3]==x[3])return k;return -1;}
static void attempt(){pr++;int s=R(48*n),x=s,l=0;do{x=step(x);l++;}while(x!=s);int k=1+R(l-1);x=s;while(k--)x=step(x);int a,p,a2,p2;face(s,a,p);face(x,a2,p2);if(a==a2)return;
  int g=gg[a][p],g2=gg[a2][p2],q=P[g][p],q2=P[g2][p2],N1,N2;N1=al[p][q2][R(3)];if(U()<GEOF){int y[4];for(int i=0;i<4;i++)y[i]=P[g][PI[N1][P[g2][i]]];N2=idx(y);if(N2<0||P[N2][p2]!=q)return;}else N2=al[p2][q][R(3)];ac+=swapmove(a,p,a2,p2,N1,N2);}
static int DB[5][4],DG[5][4];static void full(){geo(cur);VT=cur->V;ET=cur->E;CT=0;for(int i=0;i<2*ET;i++)CT+=phi(len[i])/2;static int ct[20*NM];memset(ct,0,80*n);PT=0;for(int i=0;i<20*n;i++)ct[cur->vid[i]]++;for(int i=0;i<20*n;i++)if(ct[i])PT+=psi(ct[i]);TW=alltwins();}
static int join(){for(int tr=0;tr<400;tr++){int a=R(n),p=R(4),b=nb[a][p],g=gg[a][p],q=P[g][p],o=n;for(int i=0;i<5;i++)for(int r=0;r<4;r++)setb(o+i,r,o+DB[i][r],DG[i][r]);n+=5;int da=o+R(5),dp=R(4),db=nb[da][dp],dq=P[gg[da][dp]][dp];
    int s0=R(9);for(int z=0;z<9;z++){int w=(s0+z)%9;setb(a,p,db,al[p][dq][w%3]);setb(da,dp,b,al[dp][q][w/3]);geo(cur);if(cur->V==cur->E-2*n&&tenpts(cur)){full();return 1;}}
    n-=5;setb(a,p,b,g);}return 0;}
static int adj(int c,int p){return c<n?n+nb[c][p]:va[c-n][p];}
// largest share of cells cut off by two links: remove each link, find bridges
static int neck(double&share,int&cnt){int N=2*n;share=0;cnt=0;static int dep[2*NM],lo[2*NM],sz[2*NM],par[2*NM],it[2*NM],st[2*NM];int best=0;for(int e=0;e<4*n;e++){int ra=e/4,rp=e%4;memset(dep,-1,sizeof(int)*N);int h=0;st[h++]=0;dep[0]=0;par[0]=-1;it[0]=0;lo[0]=0;sz[0]=1;int found=0;while(h){int c=st[h-1];if(it[c]<4){int k=it[c]++;int link=c<n?4*c+k:4*va[c-n][k]+pa[c-n][k];if(link==e||link==par[c])continue;int m=adj(c,k);if(dep[m]<0){dep[m]=dep[c]+1;par[m]=link;it[m]=0;lo[m]=dep[m];sz[m]=1;st[h++]=m;}else lo[c]=min(lo[c],dep[m]);}else{h--;if(h){int u=st[h-1];lo[u]=min(lo[u],lo[c]);sz[u]+=sz[c];if(lo[c]>dep[u]){found=1;best=max(best,min(sz[c],N-sz[c]));}}}}cnt+=found;}share=best;return best;}
static void loadw(const char*fn){FILE*f=fopen(fn,"r");int t0;char L[200];fgets(L,200,f);sscanf(L,"%d",&n);int a,p,b,q0,q1,q2,q3;while(fscanf(f,"%d %d %d %d %d %d %d",&a,&p,&b,&q0,&q1,&q2,&q3)==7)for(int k=0;k<12;k++)if(P[k][0]==q0&&P[k][1]==q1&&P[k][2]==q2)setb(a,p,b,k);fclose(f);full();}
static void savew(const char*fn){FILE*f=fopen(fn,"w");fprintf(f,"%d 0\n",n);for(int a=0;a<n;a++)for(int p=0;p<4;p++){const unsigned char*G=P[gg[a][p]];fprintf(f,"%d %d %d %d %d %d %d\n",a,p,nb[a][p],G[0],G[1],G[2],G[3]);}fclose(f);}
static void init(const char*seed){tables();for(int r=0;r<4;r++){int k=0;for(int i=0;i<4;i++)if(i!=r){fcor[r][k++]=i;fcor[r][k++]=M[r][i];}}strict=1;FILE*f=fopen(seed,"r");int d;fscanf(f,"%d",&d);int a,p,b,q0,q1,q2,q3;while(fscanf(f,"%d %d %d %d %d %d %d",&a,&p,&b,&q0,&q1,&q2,&q3)==7)for(int k=0;k<12;k++)if(P[k][0]==q0&&P[k][1]==q1&&P[k][2]==q2){DB[a][p]=b;DG[a][p]=k;}fclose(f);n=5;for(int a=0;a<5;a++)for(int p=0;p<4;p++)setb(a,p,DB[a][p],DG[a][p]);full();}
static void show(const char*tag){double c=CT,p9=PT;int t9=TW;int v=VT,e=ET;full();if((wp>0&&t9!=TW)||fabs(p9-PT)>1e-6||fabs(c-CT)>1e-6||v!=VT||e!=ET||VT!=ET-2*n||!tenpts(cur)){printf("BAD %f %f %d %d tw %d %d\n",c,CT,v,VT,t9,TW);exit(1);}map<int,int>H;for(int i=0;i<2*ET;i++)H[len[i]]++;double m2,h=hub(&m2)*20*n,sh;int nc;neck(sh,nc);int big=0;for(auto&x:H)if(x.first>8)big+=x.second;double D=0;for(int i=0;i<8;i++)D+=far()/8;
  printf("%s N %d bend %d (round %.0f) rings 4:%d 6:%d 8:%d more:%d | wrong/cell %.3f | unbalance/cell %.3f | busiest %.0f | dist %.2f /N^1/3 %.3f | twins %d cut off %.0f | acc %.4f\n",tag,2*n,ET-4*n,4.03*cbrt(2.*n),H[4]/2,H[6]/2,H[8]/2,big/2,CT/(2*n),PT/(2*n),h,D,D/cbrt(2.*n),TW,sh,pr?ac/(double)pr:0.);fflush(stdout);}
