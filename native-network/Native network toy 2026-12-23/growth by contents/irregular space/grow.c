#include <time.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 40000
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
static int fl(int l){return (l-6)*(l-6)/4;}static double TT=1;static int UU=0;static int XW=4;static int dl_;
static int fast(int a,int p,int a2,int p2,int k1,int k2,double lw){int b=nb[a][p],g=gg[a][p],b2=nb[a2][p2],g2=gg[a2][p2];if(a==a2||b==b2){why[0]++;return 0;}int q=P[g][p],q2=P[g2][p2];
  for(int i=0;i<4;i++)if((i!=p&&nb[a][i]==b2)||(i!=p2&&nb[a2][i]==b)){why[1]++;return 0;}
  int S[48],T[48],m=seedsV(S,a,p,b,q);m+=seedsV(S+m,a2,p2,b2,q2);int t=seedsE(T,a,p,b,q);t+=seedsE(T+t,a2,p2,b2,q2);
  int e0=localE(T,t),v0=localV(S,m);int u0=0;for(int i=0;i<e0;i++)u0+=fl(elen[i]);if(!larc(a,p,a2,p2)){why[0]++;return 0;}double q0=Q;
  setb(a,p,b2,al[p][q2][k1]);setb(a2,p2,b,al[p2][q][k2]);int ok=1;int e1=localE(T,t),v1=localV(S,m),dE=(e1-e0)/2;int u1=0;for(int i=0;i<e1;i++)u1+=fl(elen[i]);dl_=(u1-u0)/2;if(v1-v0!=dE){ok=0;why[2]++;}else if(strict&&pin){ok=0;why[4]++;}else if(!larc(a,p,a2,p2)){ok=0;why[3]++;}else if(abs(ET+dE-4*n)>XW&&abs(ET+dE-4*n)>=abs(ET-4*n)){ok=0;why[5]++;}else{double d=-dl_/TT;if(d<0&&U()>=exp(d)){ok=0;why[5]++;}}
  if(!ok){setb(a,p,b,g);setb(a2,p2,b2,g2);return 0;}UU+=dl_;VT+=v1-v0;ET+=dE;return 1;}
static double hub(double*mean2){static int ct[20*NM];memset(ct,0,sizeof(int)*20*n);int mx=0;double s2=0;for(int i=0;i<20*n;i++){int c=++ct[cur->vid[i]];if(c>mx)mx=c;}for(int i=0;i<20*n;i++)s2+=(double)ct[i]*ct[i];*mean2=s2/(20.*n);return mx/(20.*n);}
static double far(){static int d[2*NM],q[2*NM];double tot=0;int S=40;for(int k=0;k<S;k++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0,o=R(2*n);q[e++]=o;d[o]=0;while(h<e){int c=q[h++];for(int p=0;p<4;p++){int m=c<n?n+nb[c][p]:va[c-n][p];if(d[m]<0){d[m]=d[c]+1;q[e++]=m;}}}for(int i=0;i<2*n;i++)tot+=d[i];}return tot/S/(2*n);}
static void rep(const char*t,double w,double acc){geo(cur);if(cur->V!=VT||cur->E!=ET||VT!=ET-2*n){printf("BAD %d %d %d %d\n",cur->V,VT,cur->E,ET);exit(1);}double m2,h=hub(&m2);int l4=0,l6=0,lm=0;geo(cur);for(int i=0;i<2*cur->E;i++){l4+=len[i]==4;l6+=len[i]==6;if(len[i]>lm)lm=len[i];}
  printf("%s %8.0f loops/cell %.3f fours %.3f sixes %.3f longest %d | biggest point %.4f | mean distance %.2f | ten points %s | acc %.5f\n",t,w,cur->E/(2.*n),l4/2./(2*n),l6/2./(2*n),lm,h,far(),tenpts(cur)?"yes":"no",acc);fflush(stdout);}

static int score(){geo(cur);int u=0;for(int i=0;i<2*cur->E;i++)u+=fl(len[i]);return u/2;}
static void save(const char*fn){FILE*f=fopen(fn,"w");fprintf(f,"%d\n",n);for(int a=0;a<n;a++)for(int p=0;p<4;p++)fprintf(f,"%d %d %d %d %d %d %d\n",a,p,nb[a][p],P[gg[a][p]][0],P[gg[a][p]][1],P[gg[a][p]][2],P[gg[a][p]][3]);fclose(f);}

static void shells(double*c,int R_){static int d[2*NM],q[2*NM];for(int i=0;i<=R_;i++)c[i]=0;for(int o=0;o<2*n;o++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0;q[e++]=o;d[o]=0;while(h<e){int c0=q[h++];if(d[c0]<=R_)c[d[c0]]+=1./(2*n);for(int p=0;p<4;p++){int m=c0<n?n+nb[c0][p]:va[c0-n][p];if(d[m]<0){d[m]=d[c0]+1;q[e++]=m;}}}}}

static int pi_[19][7],po[8];static int fp(int a,int b,int c){for(int k=0;k<12;k++)if(P[k][0]==a&&P[k][1]==b&&P[k][2]==c)return k;return -1;}
static void insertp(){ // pocket at a random face
 int a=R(n),p=R(4),b=nb[a][p],h=gg[a][p];int xs[3],k=0;for(int g=0;g<12;g++)if(P[g][p]==po[3])xs[k++]=g;int X=xs[R(3)];int K=fp(po[4],po[5],po[6]);unsigned char Y[4];for(int i=0;i<4;i++)Y[i]=P[h][PI[X][P[K][i]]];
 for(int i=0;i<19;i++)setb(n+pi_[i][0],pi_[i][1],n+pi_[i][2],fp(pi_[i][3],pi_[i][4],pi_[i][5]));setb(a,p,n+po[2],X);setb(n+po[0],po[1],b,fp(Y[0],Y[1],Y[2]));n+=5;}
int main(int c,char**v){ // web held secondsPerPocket targetcells seed out T settleSeconds
 tables();FILE*f=fopen("pk.txt","r");for(int i=0;i<8;i++)fscanf(f,"%d",&po[i]);for(int i=0;i<19;i++)for(int j=0;j<7;j++)fscanf(f,"%d",&pi_[i][j]);fclose(f);
 f=fopen(v[1],"r");fscanf(f,"%d",&n);{int a,p,b,q0,q1,q2,q3;while(fscanf(f,"%d %d %d %d %d %d %d",&a,&p,&b,&q0,&q1,&q2,&q3)==7)setb(a,p,b,fp(q0,q1,q2));}fclose(f);
 int held=atoi(v[2]);double sp=atof(v[3]);int tgt=atoi(v[4]);x[1]^=(uint64_t)atoi(v[5])*2654435761u;for(int i=0;i<99;i++)r64();strict=1;TT=atof(v[7]);double settle=atof(v[8]);XW=held?4:1000000;struct timespec a0,b0;clock_gettime(0,&a0);double el=0,last=-1;UU=score();VT=cur->V;ET=cur->E;long acc=0,pock=0;double mark=2*n>=250?500:250;
 while(1){double E_=0;if(2*n<tgt&&(!held||ET-4*n<=0)&&el-last>=sp){int o=UU;insertp();UU=score();VT=cur->V;ET=cur->E;if(VT!=ET-2*n||!tenpts(cur)){puts("BAD insert");return 1;}pock++;last=el;}
  for(int z=0;z<3000;z++){int i=R(4*n),j,a1=i/4,r0=i%4,jj=R(4),ii=R(4);if(jj==r0||ii==r0||ii==jj)continue;int st=24*a1+cd[ii][jj][6-ii-jj-r0],mm=0,s9=st;do{s9=step(s9);mm++;}while(s9!=st);for(int y=R(mm);y>0;y--)st=step(st);int cc=st/24,co=st%24,rr=6-tri[co][0]-tri[co][1]-tri[co][2];j=cc<n?4*cc+rr:4*va[cc-n][rr]+pa[cc-n][rr];if(i!=j)acc+=fast(i/4,i%4,j/4,j%4,R(3),R(3),0);}
  clock_gettime(0,&b0);el=b0.tv_sec-a0.tv_sec+1e-9*(b0.tv_nsec-a0.tv_nsec);bool_:;int fin=2*n>=tgt&&el-last>settle;
  if(2*n>=mark||fin){if(score()!=UU||cur->V!=VT||cur->E!=ET){puts("BAD");return 1;}int h[60]={0};for(int i=0;i<2*cur->E;i++)h[len[i]<58?len[i]:58]++;double m2,hb=hub(&m2),sh[61];shells(sh,60);double md=0,s2=0;for(int i=1;i<61;i++)md+=i*sh[i],s2+=sh[i];printf("%s cells %d t %.0fs swaps/cell %.1f bend %+d mean distance %.3f biggest point %.4f score/cell %.2f fours %.3f 14+ %.3f | shells",held?"HELD":"FREE",2*n,el,acc/(2.*n),ET-4*n,md/s2,hb,UU/(2.*n),h[4]/(4.*n),(2*cur->E-h[4]-h[6]-h[8]-h[10]-h[12])/(4.*n));for(int i=1;i<13;i++)printf(" %.0f",sh[i]);puts("");fflush(stdout);if(2*n>=mark)mark*=2;if(fin)break;}}
 save(v[6]);}
