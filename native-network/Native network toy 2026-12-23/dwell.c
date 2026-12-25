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
int main(int c,char**g){int L=atoi(g[1]);T=atoi(g[2]);double bs=atof(g[3])*log(2),bt=atof(g[4])*log(2);int local=atoi(g[5]),sw=atoi(g[6]),rnd=atoi(g[7]);n=L*L*L;int K=atoi(g[9]);x[1]^=(uint64_t)atoi(g[8])*2654435761u;for(int i=0;i<99;i++)r64();
  for(int t=0;t<T;t++)for(int j=0;j<4;j++)for(int a=0;a<n;a++){int X=a%L,Y=a/L%L,Z=a/L/L;if(j==1)X=(X+1)%L;if(j==2)Y=(Y+1)%L;if(j==3)Z=(Z+1)%L;s[t][j][a]=X+L*(Y+L*Z);}
  if(rnd)for(int j=1;j<4;j++){for(int a=n-1;a>0;a--){int b=R(a+1),q=s[0][j][a];s[0][j][a]=s[0][j][b];s[0][j][b]=q;}for(int t=1;t<T;t++)memcpy(s[t][j],s[0][j],sizeof s[0][j]);}
  for(int t=0;t<T;t++)for(int j=0;j<4;j++)for(int a=0;a<n;a++)v[t][j][s[t][j][a]]=a;

  int H[TM];for(int t=0;t<T;t++)H[t]=rings(t);long acc=0,tot=0;
  for(int w=0;w<=sw;w++){
    if(w%(sw/8)==0){double h=0,m=0;for(int t=0;t<T;t++){h+=H[t];if(rings(t)!=H[t]){puts("BAD");return 1;}}
      int mn=99;for(int t=0;t<T;t++)for(int j=0;j<4;j++)m+=n-mix(t,(t+1)%T,j);
      for(int j=0;j<4;j++)for(int a=0;a<n;a++)for(int t=0;t<T;t++)if(s[t][j][a]!=s[(t+T-1)%T][j][a]){int r=1;while(r<T&&s[(t+r)%T][j][a]==s[t][j][a])r++;if(r<mn)mn=r;}
      printf("%6d ring share %.3f links changed per tick %.3f shortest life %d\n",w,h/T/(4.*n),m/(T*4.*n),mn);fflush(stdout);}
    if(w==sw)break;
    for(int k=0;k<T*4*n;k++){int t=R(T),j=R(4),a=R(n),p=R(4),q=R(4);tot++;if(p==q||p==j||q==j)continue;int b=v[t][q][s[t][p][a]];if(a==b)continue;
      int W0=U()<0.5?1:1+R(T);int full=W0==T;
      #define FL for(int i=0;i<W0;i++){int y=(t+i)%T;int A=s[y][j][a],B=s[y][j][b];s[y][j][a]=B;s[y][j][b]=A;v[y][j][B]=a;v[y][j][A]=b;}
      int z=(t+T-1)%T,e1=(t+W0-1)%T,u=(t+W0)%T;double m0=full?0:mix(z,t,j)+mix(e1,u,j);
      FL
      int ok=1;for(int c2=0;c2<2&&ok;c2++){int a2=c2?b:a;for(int y=0;y<T&&ok;y++)if(s[y][j][a2]!=s[(y+T-1)%T][j][a2]){int r=1;while(r<K&&s[(y+r)%T][j][a2]==s[y][j][a2])r++;if(r<K)ok=0;}}
      int hn[TM];if(ok){double dh=0;for(int i=0;i<W0;i++){int y=(t+i)%T;hn[y]=rings(y);dh+=hn[y]-H[y];}
        double m1=full?0:mix(z,t,j)+mix(e1,u,j);double e=bs*dh+bt*(m1-m0);if(e<0&&U()>=exp(e))ok=0;
        if(ok)for(int i=-1;i<W0&&ok;i++)if(!okstep((t+i+T)%T,(t+i+1)%T))ok=0;}
      if(ok){for(int i=0;i<W0;i++)H[(t+i)%T]=hn[(t+i)%T];acc++;}else{FL}}}
  double o[12];ball(0,o);printf("cells within r steps:");for(int r=1;r<9;r++)printf(" %.0f",o[r]);printf(" of %d | accepted %.5f\n",2*n,(double)acc/tot);}
