#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4]={1,2,3,4};static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}static inline uint64_t R(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}static inline double U(){return(R()>>11)*0x1p-53;}
#define MX 60000
int out[MX][4],in[MX][4],N;long tryA,okA,tryR,okR,rev;
static void link(int x,int f,int y){out[x][f]=y;in[y][f]=x;}
// side partners of a new event on link x -f-> z
static void sides(int x,int f,int z,int*so,int*si){for(int g=0;g<4;g++){so[g]=si[g]=-1;if(g==f)continue;int a=out[x][g];if(a>=0){int b=out[a][f];if(b>=0&&in[b][g]<0)so[g]=b;}a=in[x][g];if(a>=0){int b=out[a][f];if(b>=0&&out[b][g]<0)si[g]=b;}}
  // one partner may not be used twice, nor be an end of the link itself
  for(int g=0;g<4;g++){if(so[g]==x||so[g]==z)so[g]=-1;if(si[g]==x||si[g]==z)si[g]=-1;}}
static void del_last_into(int y){int l=N-1;if(y!=l){for(int g=0;g<4;g++){out[y][g]=out[l][g];in[y][g]=in[l][g];if(out[y][g]==l)out[y][g]=y;if(in[y][g]==l)in[y][g]=y;}for(int g=0;g<4;g++){if(out[y][g]>=0)in[out[y][g]][g]=y;if(in[y][g]>=0)out[in[y][g]][g]=y;}}N--;}
static int add(int x,int f){int z=out[x][f],so[4],si[4];if(z<0||z==x)return 0;sides(x,f,z,so,si);int y=N++;for(int g=0;g<4;g++)out[y][g]=in[y][g]=-1;link(x,f,y);link(y,f,z);for(int g=0;g<4;g++){if(so[g]>=0)link(y,g,so[g]);if(si[g]>=0)link(si[g],g,y);}return 1;}
static int rem(int y,int f,int commit){int x=in[y][f],z=out[y][f];if(x<0||z<0||x==y||z==y||x==z)return 0;int o[4],i[4];memcpy(o,out[y],16);memcpy(i,in[y],16);for(int g=0;g<4;g++)if(g!=f&&(o[g]==y||i[g]==y))return 0;
  for(int g=0;g<4;g++)if(g!=f){if(o[g]>=0)in[o[g]][g]=-1;if(i[g]>=0)out[i[g]][g]=-1;}link(x,f,z);int so[4],si[4];sides(x,f,z,so,si);int ok=1;for(int g=0;g<4;g++)if(g!=f&&(so[g]!=o[g]||si[g]!=i[g]))ok=0;
  if(ok&&commit){del_last_into(y);return 1;}link(x,f,y);link(y,f,z);for(int g=0;g<4;g++)if(g!=f){if(o[g]>=0)in[o[g]][g]=y;if(i[g]>=0)out[i[g]][g]=y;}return ok;}
static int bad(){int b=0;for(int x=0;x<N;x++)for(int g=0;g<4;g++){if(out[x][g]>=0&&(out[x][g]>=N||in[out[x][g]][g]!=x))b++;if(in[x][g]>=0&&(in[x][g]>=N||out[in[x][g]][g]!=x))b++;}return b;}
static void flat(int*L){N=L[0]*L[1]*L[2]*L[3];for(int v=0;v<N;v++){int c[4],q=v;for(int g=3;g>=0;g--){c[g]=q%L[g];q/=L[g];}for(int g=0;g<4;g++){int d[4];memcpy(d,c,16);d[g]=(d[g]+1)%L[g];link(v,g,((d[0]*L[1]+d[1])*L[2]+d[2])*L[3]+d[3]);}}}
static void ball(double*o,int rm,int K){static int dist[MX],q[MX];memset(o,0,8*(rm+1));for(int k=0;k<K;k++){for(int i=0;i<N;i++)dist[i]=-1;int s0=U()*N,h=0,t=0;q[t++]=s0;dist[s0]=0;long c[64]={0};while(h<t){int x=q[h++];if(dist[x]<64)c[dist[x]]++;for(int g=0;g<8;g++){int y=g<4?out[x][g]:in[x][g-4];if(y>=0&&dist[y]<0){dist[y]=dist[x]+1;q[t++]=y;}}}double a=0;for(int r=0;r<=rm;r++){a+=c[r];o[r]+=a/K;}}}
int main(int a,char**v){int L[4];for(int g=0;g<4;g++)L[g]=atoi(v[1+g]);int T=atoi(v[5]);long sw=atol(v[6]),ev=atol(v[7]);s[0]^=atoi(v[8])*0x9e3779b97f4a7c15ULL;for(int i=0;i<99;i++)R();double mu=0,eps=a>9?atof(v[9]):.0005;flat(L);
 {int c=0,t=0;for(int k=0;k<500;k++){int y=U()*N,f=U()*4;t++;c+=rem(y,f,0);}int n0=N;int k=0;for(int j=0;j<300;j++){int y=N;if(add(U()*N,U()*4)){}else continue;int f=0;for(f=0;f<4;f++)if(in[y][f]>=0&&out[y][f]>=0&&rem(y,f,1)){k++;break;}}printf("checks: removable in flat web %d of %d, add-then-remove %d of 300, size back %d, broken links %d\n",c,t,k,N==n0,bad());}
 double o[13];ball(o,12,30);printf("start %dx%dx%dx%d N %d ball 2 4 6 8: %.0f %.0f %.0f %.0f\n",L[0],L[1],L[2],L[3],N,o[2],o[4],o[6],o[8]);
 for(long t=1;t<=sw;t++){double na=0;for(long i=0;i<2L*T;i++){double z=exp(mu);if(R()&1){int x=U()*N,f=U()*4;tryA++;double dE=eps*((N+1.-T)*(N+1.-T)-(double)(N-T)*(N-T));double r=z*N/(N+1.)*exp(-dE);if(N<MX-2&&U()<r)okA+=add(x,f);}else{int y=U()*N,f=U()*4;tryR++;double dE=eps*((N-1.-T)*(N-1.-T)-(double)(N-T)*(N-T));double r=N/(N-1.)/z*exp(-dE);if(N>10&&U()<r)okR+=rem(y,f,1);}na+=N;}
  na/=2.*T;if(t<sw/2)mu-=.6*eps*2*(na-T)*.5; // tune price so that N sits at target, first half only
  if(t%ev==0){long u=0,e=0;int c4=0;for(int x=0;x<N;x++){int i=0,j=0;for(int g=0;g<4;g++){i+=in[x][g]>=0;j+=out[x][g]>=0;}u+=4-i;e+=(i==1&&j==1);c4+=(i==4&&j==4);}ball(o,12,30);printf("sweep %ld N %d price %.3f | unused inputs an event %.3f, full events %.2f, bare beads %.2f | ball 2 4 6 8 10: %.0f %.0f %.0f %.0f %.0f | broken %d\n",t,N,mu,(double)u/N,(double)c4/N,(double)e/N,o[2],o[4],o[6],o[8],o[10],bad());fflush(stdout);}}
 printf("accepted add %.3f remove %.3f\n",(double)okA/tryA,(double)okR/tryR);return 0;}
