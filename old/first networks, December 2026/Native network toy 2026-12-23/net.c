// Space = cells of two kinds (A,B), 4 ports each, port j of an A cell joined to port j of one B cell. s[t][j][a]=b.
// Rings about a hinge: port word i,k,j,i,k,j. Commitment 2, one full turn = 6 cells (space) or 4 (space-time square):
// weight of a ring of n cells = 2*2^(-n/full). Corners per cell are fixed, so ln W = beta * (number of closed rings) + const.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 1000
#define TM 16
static int s[TM][4][NM],v[TM][4][NM],n,T;
static const int W[4][3]={{1,2,3},{0,2,3},{0,1,3},{0,1,2}};
static inline int P(int t,int l,int a){int i=W[l][0],k=W[l][1],j=W[l][2];a=v[t][k][s[t][i][a]];a=v[t][i][s[t][j][a]];return v[t][j][s[t][k][a]];}
static int cyc(int t,int l){static char m[NM];memset(m,0,n);int c=0;for(int a=0;a<n;a++)if(!m[a]){c++;for(int b=a;!m[b];b=P(t,l,b))m[b]=1;}return c;}
static int rings(int t){int c=0;for(int l=0;l<4;l++)c+=cyc(t,l);return c;}
static int mix(int t,int u,int j){static char m[NM];memset(m,0,n);int c=0;for(int a=0;a<n;a++)if(!m[a]){c++;for(int b=a;!m[b];b=v[t][j][s[u][j][b]])m[b]=1;}return c;}
static int near2(int t,int a,int b){if(a==b)return 1;for(int p=0;p<4;p++){int c=s[t][p][a];for(int q=0;q<4;q++)if(q!=p&&v[t][q][c]==b)return 1;}return 0;}
static int okstep(int t,int u){for(int j=0;j<4;j++)for(int a=0;a<n;a++){int b=v[t][j][s[u][j][a]];if(b!=a&&!near2(t,a,b)&&!near2(u,a,b))return 0;}return 1;}
static double ball(int t,double*out){ // mean cells within r steps
  static int d[2*NM],q[2*NM];for(int r=0;r<12;r++)out[r]=0;int S=60;for(int k=0;k<S;k++){for(int i=0;i<2*n;i++)d[i]=-1;int h=0,e=0,o=R(n);q[e++]=o;d[o]=0;while(h<e){int c=q[h++];for(int p=0;p<4;p++){int m=c<n?n+s[t][p][c]:v[t][p][c-n];if(d[m]<0){d[m]=d[c]+1;q[e++]=m;}}}for(int i=0;i<2*n;i++)for(int r=d[i]<0?99:d[i];r<12;r++)out[r]+=1./S;}return 0;}
int main(int c,char**g){int L=atoi(g[1]);T=atoi(g[2]);double bs=atof(g[3])*log(2),bt=atof(g[4])*log(2);int local=atoi(g[5]),sw=atoi(g[6]),rnd=atoi(g[7]);n=L*L*L;x[1]^=(uint64_t)atoi(g[8])*2654435761u;for(int i=0;i<99;i++)r64();
  for(int t=0;t<T;t++)for(int j=0;j<4;j++)for(int a=0;a<n;a++){int X=a%L,Y=a/L%L,Z=a/L/L;if(j==1)X=(X+1)%L;if(j==2)Y=(Y+1)%L;if(j==3)Z=(Z+1)%L;s[t][j][a]=X+L*(Y+L*Z);}
  if(rnd)for(int j=1;j<4;j++){for(int a=n-1;a>0;a--){int b=R(a+1),q=s[0][j][a];s[0][j][a]=s[0][j][b];s[0][j][b]=q;}for(int t=1;t<T;t++)memcpy(s[t][j],s[0][j],sizeof s[0][j]);}
  for(int t=0;t<T;t++)for(int j=0;j<4;j++)for(int a=0;a<n;a++)v[t][j][s[t][j][a]]=a;
  int H[TM];for(int t=0;t<T;t++)H[t]=rings(t);long acc=0,tot=0;double ah=0,am=0;int na=0;
  for(int w=0;w<=sw;w++){
    if(w%(sw/8)==0){double h=0,m=0;for(int t=0;t<T;t++)h+=H[t];if(T>1)for(int t=0;t<T;t++)for(int j=0;j<4;j++)m+=n-mix(t,(t+1)%T,j);printf("%6d ring share %.3f links changed per tick %.3f\n",w,h/T/(4.*n),T>1?m/(T*4.*n):0);fflush(stdout);}
    if(w==sw)break;
    for(int k=0;k<T*4*n;k++){int t=R(T),j=R(4),a=R(n),b;tot++;
      if(local){int p=R(4),q=R(4);if(p==q||p==j||q==j)continue;b=v[t][q][s[t][p][a]];}else b=R(n);
      if(a==b)continue;int u=(t+1)%T,z=(t+T-1)%T,m0=0,m1=0;if(T>1)m0=mix(z,t,j)+mix(t,u,j);
      int A=s[t][j][a],B=s[t][j][b];s[t][j][a]=B;s[t][j][b]=A;v[t][j][B]=a;v[t][j][A]=b;
      int h=0,ok=1;if(T>1){m1=mix(z,t,j)+mix(t,u,j);}h=rings(t);
      double e=bs*(h-H[t])+bt*(m1-m0);if(e<0&&U()>=exp(e))ok=0;if(ok&&T>1&&local&&!(okstep(z,t)&&okstep(t,u)))ok=0;
      if(ok){H[t]=h;acc++;}else{s[t][j][a]=A;s[t][j][b]=B;v[t][j][A]=a;v[t][j][B]=b;}}}
  double o[12];ball(0,o);printf("cells within r steps:");for(int r=1;r<9;r++)printf(" %.0f",o[r]);printf(" of %d | accepted %.4f\n",2*n,(double)acc/tot);}
