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

#include "hinge_probe.h"
static int PA[6]={0,0,0,1,1,2},PB[6]={1,2,3,2,3,3};static int stamp[MX][24],cur=1;
static inline int nb(int x,int p,int q){int f=(q&1)?PB[p]:PA[p];return q<2?out[x][f]:in[x][f];}
static int m_(int x,int p){int m=0;for(int q=0;q<4;q++)m+=nb(x,p,q)>=0;return m;}
static int rb[24*MX];
// walk ring from leaving x by port q; returns length; tree flag
static int walk(int x,int p,int q,int*tree){int L=0,x0=x,q0=q;do{stamp[x][4*p+q]=cur;rb[L++]=x*4+q;int y=nb(x,p,q),r=(q+2)&3;for(int k=1;k<=4;k++){int t=(r+k)&3;if(nb(y,p,t)>=0){q=t;break;}}x=y;}while(x!=x0||q!=q0);
 *tree=0;if(tree&&!(L&1)){int ok=1;double V=0;for(int i=0;i<L&&ok;i++){int a=rb[i]>>2,m=0;for(int t=0;t<4;t++)if(nb(a,p,t)>=0){m++;if(stamp[a][4*p+t]!=cur)ok=0;}V+=1./m;}if(ok&&fabs(V-(L/2+1))<1e-6)*tree=1;}return L;}

static double loc(int*S,int n,int mode){double c=0;int base=cur+1;for(int p=0;p<6;p++)for(int i=0;i<n;i++){int x=S[i],m=0;for(int q=0;q<4;q++)if(nb(x,p,q)>=0){m++;if(stamp[x][4*p+q]<base){cur=cur<base?base:cur+1;int t;walk(x,p,q,&t);c+=1;if(mode==2&&t)c-=2;}}if(mode==2&&m)c+=1;}if(cur<base)cur=base;return c;}
static long nl(){long e=0;for(int x=0;x<N;x++)for(int g=0;g<4;g++)e+=out[x][g]>=0;return e;}
static double glob(int mode){static int A[MX];for(int i=0;i<N;i++)A[i]=i;return loc(A,N,mode)-(mode==2?3.:1.5)*nl();}
static int uniq(int*S,int n){int k=0;for(int i=0;i<n;i++){if(S[i]<0)continue;int d=0;for(int j=0;j<k;j++)d|=S[j]==S[i];if(!d)S[k++]=S[i];}return k;}
static void cut(int y){for(int g=0;g<4;g++){if(out[y][g]>=0)in[out[y][g]][g]=-1;if(in[y][g]>=0)out[in[y][g]][g]=-1;out[y][g]=in[y][g]=-1;}}
static int deg(int y){int d=0;for(int g=0;g<4;g++)d+=(out[y][g]>=0)+(in[y][g]>=0);return d;}
static double DC;static int veto=0;
static int addw(int x,int f,double K,int mode){int z=out[x][f],so[4],si[4];if(z<0||z==x)return 0;sides(x,f,z,so,si);int S[9]={x,z};int n=2;for(int g=0;g<4;g++){S[n++]=so[g];S[n++]=0;S[n-1]=si[g];if(n>=9)break;}
 int T[12];n=0;T[n++]=x;T[n++]=z;for(int g=0;g<4;g++){T[n++]=so[g];T[n++]=si[g];}n=uniq(T,n);double b=loc(T,n,mode);add(x,f);int y=N-1;T[n++]=y;double a=loc(T,n,mode)-(mode==2?3.:1.5)*(deg(y)-1);DC=a-b;
 if(!rem(y,f,0)||(veto&&fabs(DC)>1e-6)||U()>=exp(K*6.283185307*DC)){cut(y);link(x,f,z);N--;return 0;}return 1;}
static int remw(int y,int f,double K,int mode){if(!rem(y,f,0))return 0;int x=in[y][f],z=out[y][f],o[4],i[4];memcpy(o,out[y],16);memcpy(i,in[y],16);int T[12],n=0;T[n++]=x;T[n++]=z;for(int g=0;g<4;g++){T[n++]=o[g];T[n++]=i[g];}n=uniq(T,n);T[n]=y;double b=loc(T,n+1,mode)-(mode==2?3.:1.5)*(deg(y)-1);cut(y);link(x,f,z);double a=loc(T,n,mode);DC=a-b;
 if((veto&&fabs(DC)>1e-6)||U()>=exp(K*6.283185307*DC)){for(int g=0;g<4;g++){if(o[g]>=0)link(y,g,o[g]);if(i[g]>=0)link(i[g],g,y);}return 0;}del_last_into(y);return 1;}
static void rings(){long h[12]={0},tot=0,F=0;int mx=0;cur++;int base=cur;for(int p=0;p<6;p++)for(int x=0;x<N;x++)for(int q=0;q<4;q++)if(nb(x,p,q)>=0&&stamp[x][4*p+q]<base){cur++;int t,L=walk(x,p,q,&t);if(t)continue;F++;tot+=L;if(L>mx)mx=L;h[L<4?3:L<=8?L:L<=12?9:L<=20?10:11]++;}
 printf(" rings: mean %.2f max %d | share <4 %.3f 4 %.3f 5 %.3f 6 %.3f 7 %.3f 8 %.3f 9-12 %.3f 13-20 %.3f more %.3f\n",(double)tot/F,mx,(double)h[3]/F,(double)h[4]/F,(double)h[5]/F,(double)h[6]/F,(double)h[7]/F,(double)h[8]/F,(double)h[9]/F,(double)h[10]/F,(double)h[11]/F);}
static void pr(const char*n){long long h[4];h9_count(h);double T=h[0]+h[1]+h[2]+h[3];printf("   GPT counter, %s: loops %lld open %lld mismatch %lld degenerate %lld | turns closed %.3f open %.3f mismatch %.3f\n",n,h[1]/3,h[0],h[2],h[3],h[1]/T,h[0]/T,h[2]/T);}
int main(int a,char**v){int L[4];for(int g=0;g<4;g++)L[g]=atoi(v[1+g]);int T=atoi(v[5]);long sw=atol(v[6]),ev=atol(v[7]);s[0]^=atoi(v[8])*0x9e3779b97f4a7c15ULL;for(int i=0;i<99;i++)R();double K=atof(v[9]);int mode=atoi(v[10]);double mu=a>11?atof(v[11]):0,eps=.0005;if(mode==3){mode=2;veto=1;}flat(L);
 printf("== start %d %d %d %d target %d K %.3f mode %d | flat C/2pi Q %.1f F %.1f\n",L[0],L[1],L[2],L[3],T,K,mode,glob(1),glob(2));rings();
 {double e1=0,c=glob(mode);int k=0;for(int j=0;j<400;j++){int ok=(R()&1)?addw(U()*N,U()*4,0,mode):(N>50?remw(U()*N,U()*4,0,mode):0);if(ok){k++;double d=glob(mode);double r=fabs(d-c-DC);if(r>e1)e1=r;c=d;}}printf("local change = global change: worst gap %.2e over %d moves, broken %d\n",e1,k,bad());}
 {int n0=N;pr("after check moves");flat(L);pr("flat");add(700,1);pr("first birth");flat(L);{int y=300,f=1;rem(y,f,1);}pr("first removal");flat(L);}
 double o[13];
 for(long t=1;t<=sw;t++){double na=0;for(long i=0;i<2L*T;i++){double z=exp(mu);if(R()&1){int x=U()*N,f=U()*4;tryA++;double dE=eps*((N+1.-T)*(N+1.-T)-(double)(N-T)*(N-T));double r=z*N/(N+1.)*exp(-dE);if(N<MX-2&&U()<r)okA+=addw(x,f,K,mode);}else{int y=U()*N,f=U()*4;tryR++;double dE=eps*((N-1.-T)*(N-1.-T)-(double)(N-T)*(N-T));double r=N/(N-1.)/z*exp(-dE);if(N>10&&U()<r)okR+=remw(y,f,K,mode);}na+=N;if(cur>2000000000){memset(stamp,0,sizeof stamp);cur=1;}}
  na/=2.*T;if(t<sw/2)mu-=.6*eps*2*(na-T)*.5;
  if(t%ev==0){long u=0;int c4=0;for(int x=0;x<N;x++){int i=0,j=0;for(int g=0;g<4;g++){i+=in[x][g]>=0;j+=out[x][g]>=0;}u+=4-i;c4+=(i==4&&j==4);}ball(o,12,40);printf("sweep %ld N %d price %.2f | unused %.3f full %.3f | C/2pi an event Q %.3f F %.3f | ball 2 4 6 8 10: %.0f %.0f %.0f %.0f %.0f | acc %.4f broken %d\n",t,N,mu,(double)u/N,(double)c4/N,glob(1)/N,glob(2)/N,o[2],o[4],o[6],o[8],o[10],(double)okA/tryA,bad());rings();pr("free web");fflush(stdout);}}
 return 0;}
