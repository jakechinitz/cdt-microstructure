#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4]={1,2,3,4};static inline uint64_t rl(uint64_t x,int k){return x<<k|x>>(64-k);}static inline double U(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return(r>>11)*0x1p-53;}
int A,B,C;double e[256];unsigned char*g;
#define G(a,b,c) g[(((a)+A)%A*B+((b)+B)%B)*C+((c)+C)%C]
static int pat(int a,int b,int c){int m=0,i=0;for(int x=0;x<2;x++)for(int y=0;y<2;y++)for(int z=0;z<2;z++)m|=G(a+x,b+y,c+z)<<i++;return m;}
static double loc(int a,int b,int c){double t=0;for(int x=0;x<2;x++)for(int y=0;y<2;y++)for(int z=0;z<2;z++)t+=e[pat(a-x,b-y,c-z)];return t;}
static double tot(){double t=0;for(int a=0;a<A;a++)for(int b=0;b<B;b++)for(int c=0;c<C;c++)t+=e[pat(a,b,c)];return t;}
int main(int n,char**v){A=atoi(v[1]);B=atoi(v[2]);C=atoi(v[3]);double k=atof(v[4]),z=atof(v[5]);int full=atoi(v[6]);long T=atol(v[7]),M=atol(v[8]);s[0]^=atoi(v[9])*0x9e3779b97f4a7c15ULL;for(int i=0;i<50;i++)U();
 FILE*f=fopen("blocks.txt","r");for(int i=0;i<256;i++)fscanf(f,"%lf",e+i);fclose(f);long N=(long)A*B*C;g=malloc(N);for(long i=0;i<N;i++)g[i]=full;
 if(n>10){double Z=0,m=0,q=0;for(long S=0;S<1L<<N;S++){int c=0;for(int i=0;i<N;i++){g[i]=S>>i&1;c+=g[i];}double t=tot(),w=exp(-k*t)*pow(z,c);Z+=w;m+=w*c;q+=w*t;}printf("exact: events %.4f cost %.4f\n",m/Z,q/Z);for(long i=0;i<N;i++)g[i]=0;}
 double sn=0,sn2=0,sc=0,sc2=0,pr=0,vt=0,sm=0;long bl=0;double bn=0,bc=0,Bn=0,Bn2=0,Bc=0,Bc2=0;long nb=0,w=M/32;double early=0;
 for(long t=0;t<T+M;t++){for(long i=0;i<N;i++){int a=U()*A,b=U()*B,c=U()*C;unsigned char*p=&G(a,b,c);double o=loc(a,b,c);*p^=1;double d=loc(a,b,c)-o;double r=exp(-k*d)*(*p?z:1/z);if(r<1&&U()>r)*p^=1;}
  if(t<T)continue;long c=0,P=0;double*h=calloc(A*C*B,8);int Lt=A;for(int a=0;a<A;a++)for(int b=0;b<B;b++)for(int d=0;d<C;d++)if(G(a,b,d)){c++;P+=G(a+1,b,d)+G(a,b+1,d)+G(a,b,d+1);h[(a+b+d)%Lt]++;}
  double x=tot(),mu=(double)c/Lt,vv=0,s2=0;for(int i=0;i<Lt;i++){vv+=(h[i]-mu)*(h[i]-mu)/Lt;}free(h);double f1=(double)c/N;sn+=c;sc+=x;pr+=P/(3.*N)-f1*f1;vt+=vv/(mu*(1-f1)+1e-9)*Lt/(Lt-1.);bn+=c;bc+=x;if(++bl==w){Bn+=bn/w;Bn2+=bn/w*(bn/w);Bc+=bc/w;Bc2+=bc/w*(bc/w);nb++;bl=0;bn=bc=0;}}
 printf("strength %.4f z %.2f start %s: events a place %.5f +- %.5f, cost a place %.5f +- %.5f | side pairs above chance %+.5f | spread per tick / pure chance %.3f\n",k,z,full?"full ":"empty",sn/M/N,sqrt(fabs(Bn2/nb-Bn/nb*Bn/nb)/nb)/N,sc/M/N,sqrt(fabs(Bc2/nb-Bc/nb*Bc/nb)/nb)/N,pr/M,vt/M);
 if(getenv("OUT")){f=fopen(getenv("OUT"),"wb");fwrite(g,1,N,f);fclose(f);}return 0;}
