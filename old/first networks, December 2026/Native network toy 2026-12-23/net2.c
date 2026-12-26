// Space network with turned connections (holonomy). A cells and B cells, 4 ports each, every A port joined to one B port.
// Each bond carries an even permutation G (A ports -> B ports): the neighbour is the mirror copy, turned by a rotation of the cell.
// Ring rule = the paper's six-ring word (i,k,j,i,k,j) carried through the bonds: walker state (cell, entry port, image of previous entry, axis port).
// Each cell has 12 corners. A ring of m cells has weight 2^(1-m/6) (full turn = six cells), so ln W = ln2 * (#rings) + const.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 1024
static int n,nb[NM][4],va[NM][4];static unsigned char gg[NM][4],pa[NM][4];
static unsigned char P[12][4],PI[12][4],tri[24][3],cd[4][4][4];static int al[4][4][3];
static int *mark,stamp=0;
static void tables(){int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;int p[4]={a,b,c,d},inv=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)inv+=p[i]>p[j];if(inv&1)continue;for(int i=0;i<4;i++){P[k][i]=p[i];PI[k][p[i]]=i;}k++;}
  int c[4][4]={{0}};for(int g=0;g<12;g++)for(int p=0;p<4;p++)al[p][P[g][p]][c[p][P[g][p]]++]=g;
  k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int l=0;l<4;l++){if(a==b||a==l||b==l)continue;tri[k][0]=a;tri[k][1]=b;tri[k][2]=l;cd[a][b][l]=k++;}}
static inline int step(int s){int code=s%24,c=s/24,in=tri[code][0],pv=tri[code][1],l=tri[code][2],r=6-in-pv-l;
  if(c<n){const unsigned char*G=P[gg[c][r]];return (n+nb[c][r])*24+cd[G[r]][G[in]][G[l]];}
  c-=n;{int a=va[c][r],p=pa[c][r];const unsigned char*G=PI[gg[a][p]];return a*24+cd[p][G[in]][G[l]];}}
static int through(int*sd,int ns){stamp++;int c=0;for(int i=0;i<ns;i++){int s=sd[i];if(mark[s]==stamp)continue;c++;do{mark[s]=stamp;s=step(s);}while(mark[s]!=stamp);}return c;}
static long hist[64];static int full(){stamp++;int c=0;memset(hist,0,sizeof hist);for(int s0=0;s0<48*n;s0++){if(mark[s0]==stamp)continue;c++;int s=s0,len=0;do{mark[s]=stamp;s=step(s);len++;}while(s!=s0);hist[len<63?len:63]+=len;}return c;}
static int seeds(int*sd,int a,int p){int k=0,b=nb[a][p],q=P[gg[a][p]][p];for(int c=0;c<24;c++){if(tri[c][0]!=p&&tri[c][1]!=p&&tri[c][2]!=p)sd[k++]=a*24+c;if(tri[c][0]!=q&&tri[c][1]!=q&&tri[c][2]!=q)sd[k++]=(n+b)*24+c;}return k;}
static void setb(int a,int p,int b,int g){nb[a][p]=b;gg[a][p]=g;int q=P[g][p];va[b][q]=a;pa[b][q]=p;}
static int distinct(int a){for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(nb[a][i]==nb[a][j])return 0;return 1;}
static int DN=1;
// returns change in directed cycles, leaves the move applied; caller may undo with the saved values
static int sv[6];
static int swapm(int a,int p,int a2,int p2,int k1,int k2){int sd[64],ns=seeds(sd,a,p);ns+=seeds(sd+ns,a2,p2);int c0=through(sd,ns);
  int b=nb[a][p],g=gg[a][p],q=P[g][p],b2=nb[a2][p2],g2=gg[a2][p2],q2=P[g2][p2];sv[0]=b;sv[1]=g;sv[2]=b2;sv[3]=g2;
  setb(a,p,b2,al[p][q2][k1]);setb(a2,p2,b,al[p2][q][k2]);if(DN&&!(distinct(a)&&distinct(a2)))return -9999;return through(sd,ns)-c0;}
static void unswap(int a,int p,int a2,int p2){setb(a,p,sv[0],sv[1]);setb(a2,p2,sv[2],sv[3]);}
static int twistm(int a,int p,int k){int sd[32],ns=seeds(sd,a,p),c0=through(sd,ns);sv[1]=gg[a][p];int q=P[gg[a][p]][p];setb(a,p,nb[a][p],al[p][q][k]);return through(sd,ns)-c0;}
static int pick(int*a,int*p,int*a2,int*p2,int local){
  if(local==0){*a=R(n);*p=R(4);*a2=R(n);*p2=R(4);return *a!=*a2;}
  if(U()<0.5){*a=R(n);*p=R(4);int s=R(4);if(s==*p)return 0;int b0=nb[*a][s],q0=P[gg[*a][s]][s],u=R(4);if(u==q0)return 0;*a2=va[b0][u];int w=pa[b0][u];*p2=R(4);if(*p2==w||*a2==*a)return 0;return 1;}
  int b=R(n),q=R(4),t=R(4);if(t==q)return 0;int a0=va[b][t],w0=pa[b][t],u=R(4);if(u==w0)return 0;int b2=nb[a0][u],w=P[gg[a0][u]][u],q2=R(4);if(q2==w||b2==b)return 0;
  *a=va[b][q];*p=pa[b][q];*a2=va[b2][q2];*p2=pa[b2][q2];return *a!=*a2;}
static void ball(double*out){static int d[2*NM],q[2*NM];for(int r=0;r<12;r++)out[r]=0;int S=80;for(int k=0;k<S;k++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0,o=R(2*n);q[e++]=o;d[o]=0;while(h<e){int c=q[h++];for(int p=0;p<4;p++){int m=c<n?n+nb[c][p]:va[c-n][p];if(d[m]<0){d[m]=d[c]+1;q[e++]=m;}}}for(int i=0;i<2*n;i++)for(int r=d[i]<0?99:d[i];r<12;r++)out[r]+=1./S;}}
static void report(long w,int cyc,double acc){int c=full();if(c!=cyc){printf("BAD count %d %d\n",c,cyc);exit(1);}double tot=48.*n,o[12];ball(o);
  printf("%7ld loops/cell %.3f | corners in loops of 2:%.2f 4:%.3f 6:%.3f 8:%.3f 10:%.3f 12+:%.3f | within 3,5 steps: %.0f %.0f | acc %.4f\n",w,c/2./(2*n),hist[2]/tot,hist[4]/tot,hist[6]/tot,hist[8]/tot,hist[10]/tot,1-(hist[2]+hist[4]+hist[6]+hist[8]+hist[10])/tot,o[3],o[5],acc);fflush(stdout);}
int main(int c,char**g){tables();int L=atoi(g[1]);double be=atof(g[2])*log(2)/2;int local=atoi(g[3]),sw=atoi(g[4]);DN=atoi(g[5]);int tw=atoi(g[6]),seed=atoi(g[7]),mode=c>8?atoi(g[8]):0;
  n=L*L*L;x[1]^=(uint64_t)seed*2654435761u;for(int i=0;i<99;i++)r64();mark=calloc(48*n,sizeof(int));
  for(int j=0;j<4;j++)for(int a=0;a<n;a++){int X=a%L,Y=a/L%L,Z=a/L/L;if(j==1)X=(X+1)%L;if(j==2)Y=(Y+1)%L;if(j==3)Z=(Z+1)%L;setb(a,j,X+L*(Y+L*Z),0);}
  int cyc=full();
  if(mode==1){ // list the effect of every single change to flat space
    long ht[64]={0},hs[64]={0};for(int a=0;a<n;a++)for(int p=0;p<4;p++)for(int k=0;k<3;k++){if(al[p][p][k]==0)continue;int d=twistm(a,p,k);ht[d+32]++;setb(a,p,nb[a][p],0);}
    for(int a=0;a<n;a++)for(int p=0;p<4;p++)for(int a2=0;a2<n;a2++)for(int p2=0;p2<4;p2++){if(a2==a)continue;int near=0;for(int s=0;s<4;s++)for(int u=0;u<4;u++)if(s!=p&&va[nb[a][s]][u]==a2&&pa[nb[a][s]][u]!=p2&&u!=P[gg[a][s]][s])near=1;if(!near)continue;
      for(int k1=0;k1<3;k1++)for(int k2=0;k2<3;k2++){int d=swapm(a,p,a2,p2,k1,k2);if(d>-9999)hs[d+32]++;unswap(a,p,a2,p2);}}
    printf("single turn of one connection, change in loops (x2): ");for(int i=0;i<64;i++)if(ht[i])printf("%d:%ld ",i-32,ht[i]);printf("\nsingle local swap (any turning), change in loops (x2): ");for(int i=0;i<64;i++)if(hs[i])printf("%d:%ld ",i-32,hs[i]);printf("\n");return 0;}
  long acc=0,tot=0;report(0,cyc,0);double tgt=atof(g[2]);int best=0;
  for(long w=1;w<=sw;w++){double bb=tgt;if(mode==2){double f=(w-sw/4.)/(sw/2.);f=f<0?0:f>1?1:f;bb=0.3+(tgt-0.3)*f;}if(mode==3&&w<=atoi(g[10]))bb=1;be=bb*log(2)/2;if(mode==3&&w==atoi(g[10]))report(w,cyc,0);if(cyc>best&&w>sw/4)best=cyc;for(int k=0;k<8*n;k++){tot++;
      if(tw&&U()<0.3){int a=R(n),p=R(4),k1=R(3),q=P[gg[a][p]][p];if(al[p][q][k1]==gg[a][p])continue;int old=gg[a][p],d=twistm(a,p,k1);if(d>=0||U()<exp(be*d)){cyc+=d;acc++;}else setb(a,p,nb[a][p],old);continue;}
      int a,p,a2,p2;if(!pick(&a,&p,&a2,&p2,local))continue;int k1=tw?R(3):-1,k2=tw?R(3):-1;
      if(!tw){ // straight only: keep the label-preserving turning
        int q=P[gg[a][p]][p],q2=P[gg[a2][p2]][p2];k1=k2=-1;for(int k=0;k<3;k++){if(al[p][q2][k]==0)k1=k;if(al[p2][q][k]==0)k2=k;}if(k1<0||k2<0)continue;}
      int d=swapm(a,p,a2,p2,k1,k2);if(d>-9999&&(d>=0||U()<exp(be*d))){cyc+=d;acc++;}else unswap(a,p,a2,p2);}
    if(w%(sw/8)==0)report(w,cyc,(double)acc/tot);}
  if(mode==2)printf("best loops/cell after scramble %.3f final %.3f\n",best/2./(2*n),cyc/2./(2*n));
  if(c>9&&mode!=3){FILE*f=fopen(g[9],"w");fprintf(f,"%d\n",n);for(int a=0;a<n;a++)for(int p=0;p<4;p++)fprintf(f,"%d %d %d %d %d %d\n",a,p,nb[a][p],P[gg[a][p]][0],P[gg[a][p]][1],P[gg[a][p]][2]);fclose(f);}
  return 0;}
