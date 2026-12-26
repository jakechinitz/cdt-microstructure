#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 400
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
static int vs[20*NM],vl[20*NM],es[48*NM],el[48*NM],sv_=0,qv[20*NM];static int pin;static int VT,ET;
static int localV(const int*sd,int ns){sv_++;int c=0;pin=0;static int cs[2*NM],ct=0;for(int z=0;z<ns;z++){if(vs[sd[z]]==sv_)continue;ct++;int h=0,e=0;qv[e++]=sd[z];vs[sd[z]]=sv_;vl[sd[z]]=c;while(h<e){int x=qv[h++],ce=x/10,k=x%10;if(cs[ce]==ct)pin=1;cs[ce]=ct;
    #define GO(y) {int Y=y;if(vs[Y]!=sv_){vs[Y]=sv_;vl[Y]=c;qv[e++]=Y;}}
    if(ce<n){if(k<4){for(int r=0;r<4;r++)if(r!=k){const unsigned char*G=P[gg[ce][r]];GO(10*(n+nb[ce][r])+M[G[r]][G[k]])}}
      else for(int r=0;r<4;r++)for(int i=0;i<4;i++)if(i!=r&&M[r][i]==k){const unsigned char*G=P[gg[ce][r]];GO(10*(n+nb[ce][r])+G[i])}}
    else{int b=ce-n;if(k<4){for(int q=0;q<4;q++)if(q!=k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GO(10*a+M[r][I[k]])}}
      else for(int q=0;q<4;q++)for(int i=0;i<4;i++)if(i!=q&&M[q][i]==k){int a=va[b][q],r=pa[b][q];const unsigned char*I=PI[gg[a][r]];GO(10*a+I[i])}}}
    c++;}return c;}
static int elen[64];
static int localE(const int*sd,int ns){static int se=0;se++;int c=0;for(int z=0;z<ns;z++){if(es[sd[z]]==se)continue;int s=sd[z],l=0;do{es[s]=se;el[s]=c;s=step(s);l++;}while(s!=sd[z]);elen[c++]=l;}return c;}
static int seedsV(int*sd,int a,int r,int b,int q){int k=0;for(int i=0;i<4;i++){if(i!=r){sd[k++]=10*a+i;sd[k++]=10*a+M[r][i];}if(i!=q){sd[k++]=10*(n+b)+i;sd[k++]=10*(n+b)+M[q][i];}}return k;}
static int seedsE(int*sd,int a,int r,int b,int q){int k=0;for(int c=0;c<24;c++){if(tri[c][0]!=r&&tri[c][1]!=r&&tri[c][2]!=r)sd[k++]=24*a+c;if(tri[c][0]!=q&&tri[c][1]!=q&&tri[c][2]!=q)sd[k++]=24*(n+b)+c;}return k;}
static int larc(int a,int r,int a2,int r2){Q=0;int v[2][6],e[2][6],L[2][6];for(int t=0;t<2;t++){int A=t?a2:a,Rr=t?r2:r,k=0,m=0;for(int i=0;i<4;i++)if(i!=Rr){v[t][k++]=vl[10*A+i];v[t][k++]=vl[10*A+M[Rr][i]];}
    for(int j=0;j<4;j++)for(int i=0;i<4;i++){if(i==j||i==Rr||j==Rr)continue;int l=6-i-j-Rr,s1=24*A+cd[i][j][l];int b=nb[A][Rr];const unsigned char*G=P[gg[A][Rr]];
      // reverse direction of the same segment: the strand that leaves the partner cell through this face
      int s2=24*A+cd[Rr][j][l];int i1=el[s1];int y=s2;/* s2 leaves face i, having come in through Rr: find its label by stepping back through the B side */
      int q=G[Rr];int back=-1;for(int c=0;c<24;c++){if(tri[c][0]==q||tri[c][1]==q||tri[c][2]==q)continue;if(step(24*(n+b)+c)==s2){back=el[24*(n+b)+c];break;}}e[t][m]=i1<back?i1:back;L[t][m++]=elen[i1];(void)y;}}
  for(int t=0;t<2;t++)for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)if(v[t][i]==v[t][j]||e[t][i]==e[t][j])return 0;int sv=0,se=0;for(int i=0;i<6;i++)for(int j=0;j<6;j++){sv+=v[0][i]==v[1][j];if(e[0][i]==e[1][j]){se++;Q+=1./L[0][i];}}return se>=1&&se<6&&sv==se+1?se:0;}
static int fast(int a,int p,int a2,int p2,int k1,int k2,double lw){int b=nb[a][p],g=gg[a][p],b2=nb[a2][p2],g2=gg[a2][p2];if(a==a2||b==b2){why[0]++;return 0;}int q=P[g][p],q2=P[g2][p2];
  for(int i=0;i<4;i++)if((i!=p&&nb[a][i]==b2)||(i!=p2&&nb[a2][i]==b)){why[1]++;return 0;}
  int S[48],T[48],m=seedsV(S,a,p,b,q);m+=seedsV(S+m,a2,p2,b2,q2);int t=seedsE(T,a,p,b,q);t+=seedsE(T+t,a2,p2,b2,q2);
  int e0=localE(T,t),v0=localV(S,m);if(!larc(a,p,a2,p2)){why[0]++;return 0;}double q0=Q;
  setb(a,p,b2,al[p][q2][k1]);setb(a2,p2,b,al[p2][q][k2]);int ok=1;int e1=localE(T,t),v1=localV(S,m),dE=(e1-e0)/2;if(v1-v0!=dE){ok=0;why[2]++;}else if(strict&&pin){ok=0;why[4]++;}else if(!larc(a,p,a2,p2)){ok=0;why[3]++;}else{double d=lw*dE+log(Q/q0);if(d<0&&U()>=exp(d)){ok=0;why[5]++;}}
  if(!ok){setb(a,p,b,g);setb(a2,p2,b2,g2);return 0;}VT+=v1-v0;ET+=dE;return 1;}

// ---- list every legal swap of the present web: change in loops, turned or not
#define ALLK
static double SU[2][128];static long NL;typedef struct{short a,p,a2,p2,k1,k2,d,h;}Mv;static Mv ML[20000];
static int enumr(int strictq){geo(cur);NL=0;static int fv[4*NM][6],fe[4*NM][6];static char good[4*NM];int F=4*n;
  for(int i=0;i<F;i++){hex(cur,i/4,i%4,fv[i],fe[i]);good[i]=1;for(int x=0;x<6;x++)for(int y=x+1;y<6;y++)if(fv[i][x]==fv[i][y]||fe[i][x]==fe[i][y])good[i]=0;}
  // faces on each loop
  static int hd[48*NM],nx[24*NM],who[24*NM];for(int i=0;i<48*n;i++)hd[i]=-1;int c=0;for(int i=0;i<F;i++)if(good[i])for(int x=0;x<6;x++){nx[c]=hd[fe[i][x]];who[c]=i;hd[fe[i][x]]=c++;}
  static int seen[4*NM],st=0;for(int i=0;i<F;i++)if(good[i]){st++;for(int x=0;x<6;x++)for(int z=hd[fe[i][x]];z>=0;z=nx[z]){int j=who[z];if(j<=i||seen[j]==st)continue;seen[j]=st;int a=i/4,p=i%4,a2=j/4,p2=j%4,b=nb[a][p],b2=nb[a2][p2];if(a==a2||b==b2)continue;
      int sv=0,se=0;for(int u=0;u<6;u++)for(int w=0;w<6;w++){sv+=fv[i][u]==fv[j][w];se+=fe[i][u]==fe[j][w];}if(!(se>=1&&se<6&&sv==se+1))continue;int bad=0;
      for(int r=0;r<4;r++)if((r!=p&&nb[a][r]==b2)||(r!=p2&&nb[a2][r]==b))bad=1;if(bad)continue;
      int g=gg[a][p],g2=gg[a2][p2],q=P[g][p],q2=P[g2][p2];int S[48],T[48],m=seedsV(S,a,p,b,q);m+=seedsV(S+m,a2,p2,b2,q2);int t=seedsE(T,a,p,b,q);t+=seedsE(T+t,a2,p2,b2,q2);int e0=localE(T,t),v0=localV(S,m);
      for(int k1=0;k1<3;k1++)for(int k2=0;k2<3;k2++){int N1=al[p][q2][k1],N2=al[p2][q][k2];
#ifndef ALLK
{int h=0;for(int y=0;y<4;y++)if(PI[g][P[N2][PI[g2][P[N1][y]]]]!=y)h=1;if(h)continue;}
#endif
setb(a,p,b2,N1);setb(a2,p2,b,N2);int e1=localE(T,t),v1=localV(S,m),d=(e1-e0)/2;
        if(v1-v0==d&&!(strictq&&pin)&&larc(a,p,a2,p2)){int h=0;for(int y=0;y<4;y++){int z1=PI[g][P[N2][PI[g2][P[N1][y]]]];if(z1!=y)h=1;}Mv M_={a,p,a2,p2,k1,k2,d,h};if(NL<20000)ML[NL++]=M_;}
        setb(a,p,b,g);setb(a2,p2,b2,g2);}}}
  return NL;}
static double hub(double*mean2){static int ct[20*NM];memset(ct,0,sizeof(int)*20*n);int mx=0;double s2=0;for(int i=0;i<20*n;i++){int c=++ct[cur->vid[i]];if(c>mx)mx=c;}for(int i=0;i<20*n;i++)s2+=(double)ct[i]*ct[i];*mean2=s2/(20.*n);return mx/(20.*n);}
static double far(){static int d[2*NM],q[2*NM];double tot=0;int S=40;for(int k=0;k<S;k++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0,o=R(2*n);q[e++]=o;d[o]=0;while(h<e){int c=q[h++];for(int p=0;p<4;p++){int m=c<n?n+nb[c][p]:va[c-n][p];if(d[m]<0){d[m]=d[c]+1;q[e++]=m;}}}for(int i=0;i<2*n;i++)tot+=d[i];}return tot/S/(2*n);}
static void rep(const char*t,double w,double acc){geo(cur);if(cur->V!=VT||cur->E!=ET||VT!=ET-2*n){printf("BAD %d %d %d %d\n",cur->V,VT,cur->E,ET);exit(1);}double m2,h=hub(&m2);int l4=0,l6=0,lm=0;geo(cur);for(int i=0;i<2*cur->E;i++){l4+=len[i]==4;l6+=len[i]==6;if(len[i]>lm)lm=len[i];}
  printf("%s %8.0f loops/cell %.3f fours %.3f sixes %.3f longest %d | biggest point %.4f | mean distance %.2f | ten points %s | acc %.5f\n",t,w,cur->E/(2.*n),l4/2./(2*n),l6/2./(2*n),lm,h,far(),tenpts(cur)?"yes":"no",acc);fflush(stdout);}

#include <unordered_map>
#include <vector>
#include <string>
#include <algorithm>
#include <map>
using namespace std;
// canonical string: root cell + frame, walk in port order. A roots use even frames; B roots use the mirror reading.
static unsigned char Sg[24][4],Si[24][4];static int sgn_[24];
static void perms24(){int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;int p[4]={a,b,c,d},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];for(int i=0;i<4;i++){Sg[k][i]=p[i];Si[k][p[i]]=i;}sgn_[k]=v&1;k++;}}
static int aut;static string canon(){string best;aut=0;static int id[2*NM];static unsigned char fr[2*NM][4];static int q[2*NM];
 for(int root=0;root<2*n;root++)for(int f=0;f<24;f++){if(sgn_[f]!=(root>=n))continue; // frame: new label i -> old port fr[i]
   for(int i=0;i<2*n;i++)id[i]=-1;int h=0,e=0;q[e++]=root;id[root]=0;memcpy(fr[root],Sg[f],4);string s;s.reserve(2*n*2*2);bool dead=false;int cmp=best.empty()?-1:0;
   while(h<e&&!dead){int c=q[h++];bool isA=c<n;for(int i=0;i<4;i++){int p=fr[c][i];int m;unsigned char T[4];if(isA){m=n+nb[c][p];for(int j=0;j<4;j++)T[j]=P[gg[c][p]][fr[c][j]];}else{int a=va[c-n][p],r=pa[c-n][p];m=a;for(int j=0;j<4;j++)T[j]=PI[gg[a][r]][fr[c][j]];}
      if(id[m]<0){id[m]=e;q[e++]=m;memcpy(fr[m],T,4);s.push_back((char)id[m]);s.push_back((char)99);}
      else{int inv[4];for(int j=0;j<4;j++)inv[fr[m][j]]=j;int code=inv[T[0]]*16+inv[T[1]]*4+inv[T[2]];s.push_back((char)id[m]);s.push_back((char)code);}
      if(cmp==0){size_t z=s.size();for(size_t y=z-2;y<z;y++){if((unsigned char)s[y]<(unsigned char)best[y]){cmp=-1;break;}if((unsigned char)s[y]>(unsigned char)best[y]){dead=true;break;}}if(dead)break;}}}
   if(dead)continue;if(cmp<0){best=s;aut=1;}else aut++;}
 return best;}
struct St{vector<signed char> nb_;vector<unsigned char> g_;int X;int aut;int hubn;};
static void ld(const St&s){for(int a=0;a<n;a++)for(int p=0;p<4;p++)setb(a,p,s.nb_[4*a+p],s.g_[4*a+p]);}
static St mk(int A){St s;s.nb_.resize(4*n);s.g_.resize(4*n);for(int a=0;a<n;a++)for(int p=0;p<4;p++){s.nb_[4*a+p]=nb[a][p];s.g_[4*a+p]=gg[a][p];}geo(cur);s.X=cur->E-4*n;s.aut=A;double m2;s.hubn=(int)(hub(&m2)*20*n+.5);return s;}
int main(int c,char**v){tables();perms24();FILE*f=fopen(v[1],"r");fscanf(f,"%d",&n);{int a,p,b,q0,q1,q2,q3;while(fscanf(f,"%d %d %d %d %d %d %d",&a,&p,&b,&q0,&q1,&q2,&q3)==7)for(int k=0;k<12;k++)if(P[k][0]==q0&&P[k][1]==q1&&P[k][2]==q2)setb(a,p,b,k);}fclose(f);
 long cap=atol(v[2]);geo(cur);printf("cells %d ten points %d four distinct %d torn %d\n",2*n,tenpts(cur),(int)distinct(0),cur->V!=cur->E-2*n);if(!tenpts(cur)){return 0;}
 vector<St> S;unordered_map<string,int> I;string k0=canon();S.push_back(mk(aut));I[k0]=0;FILE*o=fopen(v[3],"w");long bad=0;size_t lev=1;int depth=0;
 for(size_t i=0;i<S.size();i++){if(i==lev){depth++;printf("depth %d total classes %zu\n",depth,S.size());fflush(stdout);lev=S.size();if((long)S.size()>cap)break;}ld(S[i]);int k=enumr(1);vector<Mv> L(ML,ML+k);map<int,int> T;for(auto&M_:L){ld(S[i]);int b=nb[M_.a][M_.p],b2=nb[M_.a2][M_.p2],q=P[gg[M_.a][M_.p]][M_.p],q2=P[gg[M_.a2][M_.p2]][M_.p2];setb(M_.a,M_.p,b2,al[M_.p][q2][M_.k1]);setb(M_.a2,M_.p2,b,al[M_.p2][q][M_.k2]);string s=canon();auto it=I.find(s);int j;if(it==I.end()){j=S.size();I[s]=j;S.push_back(mk(aut));}else j=it->second;T[j]++;}
   fprintf(o,"%zu %d %d %d %d",i,S[i].X,S[i].aut,S[i].hubn,k);for(auto&t:T)fprintf(o," %d:%d",t.first,t.second);fprintf(o,"\n");}
 fclose(o);printf("classes %zu %s\n",S.size(),(long)S.size()>cap?"(cut)":"COMPLETE");}
