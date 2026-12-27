#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
static uint64_t s[4]={1,2,3,4};static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}static inline double U(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return(r>>11)*0x1p-53;}
int n,T;double e[256],WP[13];unsigned char*g;
// cell (t,a,b): t=a+b+c. forward neighbours of (t,a,b): (t+1,a+1,b) (t+1,a,b+1) (t+1,a,b)
#define G(t,a,b) g[((((t)%T+T)%T)*n+(((a)%n+n)%n))*n+(((b)%n+n)%n)]
static int pat(int t,int a,int b){int m=0,i=0;for(int x=0;x<2;x++)for(int y=0;y<2;y++)for(int z=0;z<2;z++)m|=G(t+x+y+z,a+x,b+y)<<i++;return m;}
static double loc(int t,int a,int b){double q=0;for(int x=0;x<2;x++)for(int y=0;y<2;y++)for(int z=0;z<2;z++)q+=e[pat(t-x-y-z,a-x,b-y)];return q;}
static inline int nbs(int t,int a,int b){return G(t+1,a+1,b)+G(t+1,a,b+1)+G(t+1,a,b)+G(t-1,a-1,b)+G(t-1,a,b-1)+G(t-1,a,b);}
int main(int c_,char**v){n=atoi(v[1]);T=atoi(v[2]);double k=atof(v[3]),w=atof(v[4]);long th=atol(v[5]),M=atol(v[6]);int st=atoi(v[7]);int flip=atoi(v[8]);s[0]^=atoi(v[9])*0x9e3779b97f4a7c15ULL;for(int i=0;i<50;i++)U();
 FILE*f=fopen("blocks.txt","r");for(int i=0;i<256;i++)fscanf(f,"%lf",e+i);fclose(f);for(int i=0;i<13;i++)WP[i]=pow(w,i-6);long N=(long)n*n*T;g=calloc(N,1);if(st)for(int t=T/2;t<T;t++)memset(g+(long)t*n*n,1,n*n);
 double z=exp(k*(e[255]))/1.;/* full and empty sheet weigh the same: cost per place of a full sheet is e[255] */
 double*D=calloc(T,8),m=0,m2=0,lo=0,hi=0;long sw=0,big=0;int state=-1;double*prof=calloc(T,8);
 for(long q=0;q<th+M;q++){for(long i=0;i<N;i++){int t=U()*T,a=U()*n,b=U()*n;unsigned char*p=&G(t,a,b);int nb=nbs(t,a,b);double o=k?loc(t,a,b):0;*p^=1;double d=k?loc(t,a,b)-o:0;double r=exp(-k*d)*(*p?z:1/z)*(*p?WP[6+6-2*nb]:WP[6+2*nb-6]);if(r<1&&U()>r)*p^=1;}
  if(q<th)continue;double h[4096];double c=0;for(int t=0;t<T;t++){h[t]=0;for(int j=0;j<n*n;j++)h[t]+=g[(long)t*n*n+j];c+=h[t];prof[t]+=h[t]/(n*n)/M;}
  double x=c/N;m+=x;m2+=fabs(2*x-1);for(int d=1;d<=T/2;d*=2)for(int t=0;t<T;t++)D[d]+=(h[(t+d)%T]-h[t])*(h[(t+d)%T]-h[t])/T/(n*n);
  if(flip){for(int t=0;t<T;t++){int y=h[t]>.8*n*n?1:h[t]<.2*n*n?0:-1;if(y>=0){if(state>=0&&y!=state)sw++;state=y;big++;}}}}
 printf("w %.3f strength %.4f box %d^2 x %d: filled %.3f order %.3f |",w,k,n,T,m/M,m2/M);if(!flip){printf(" first half %.2f second half %.2f | D(1 2 4 8) %.3f %.3f %.3f %.3f",({double q=0;for(int t=2;t<T/2-2;t++)q+=prof[t];q/(T/2-4);}),({double q=0;for(int t=T/2+2;t<T-2;t++)q+=prof[t];q/(T/2-4);}),D[1]/M,D[2]/M,D[4]/M,D[8]/M);}else printf(" whole-row starts or ends per tick %.2e",(double)sw/big);printf("\n");return 0;}
