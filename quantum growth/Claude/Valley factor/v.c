#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef unsigned u;int X,Y,A;size_t M;double*r,*l,*o;u*rep,*reps;int*mul;int nr;u P[32][3];double z,Rr;
static u site(int x,int y){return ((x%X+X)%X)+X*((y%Y+Y)%Y);}
static u sh(u S,int a,int b){u T=0;for(u q=S;q;q&=q-1){int i=__builtin_ctz(q);T|=1u<<site(i%X+a,i/X+b);}return T;}
// for one S: list allowed cells with strengths; walk all subsets
static int cells(u S,int*c,double*f,int*pn){int k=0;for(int i=0;i<A;i++){int p=((S>>P[i][0])&1)+((S>>P[i][1])&1)+((S>>P[i][2])&1);if(p){c[k]=i;pn[k]=p;f[k++]=z*(p>1?Rr:1);}}return k;}
static double W[1<<18];static u T[1<<18];
static size_t walk(u S){int c[32],pn[32];double f[32];int k=cells(S,c,f,pn);W[0]=1;T[0]=0;size_t n=1;for(int i=0;i<k;i++){for(size_t j=0;j<n;j++){W[n+j]=W[j]*f[i];T[n+j]=T[j]|1u<<c[i];}n*=2;}return n;}
double lam(int it,int both){double L=0,old=0;for(int t=0;t<it;t++){double m=0;for(int a=0;a<nr;a++){size_t n=walk(reps[a]);double s=0;for(size_t j=1;j<n;j++)s+=W[j]*r[T[j]];o[a]=s;if(s>m)m=s;}
   static int*id=0;if(!id){id=malloc(M*4);for(int a=0;a<nr;a++)id[reps[a]]=a;}for(size_t S=1;S<M;S++)r[S]=o[id[rep[S]]]/m;L=m;if(fabs(L-old)<1e-7*L)break;old=L;}
 if(both){double*g=malloc(M*8);old=0;for(int t=0;t<it;t++){memset(g,0,M*8);for(int a=0;a<nr;a++){size_t n=walk(reps[a]);double w=l[reps[a]]*mul[a];for(size_t j=1;j<n;j++)g[T[j]]+=w*W[j];}
   double m=0;double*h=calloc(M,8);for(size_t S=1;S<M;S++){h[rep[S]]+=g[S];m+=g[S];}int*cn=calloc(M,4);for(size_t S=1;S<M;S++)cn[rep[S]]++;for(size_t S=1;S<M;S++)l[S]=h[rep[S]]/cn[rep[S]]/m;free(h);free(cn);if(fabs(m-old)<1e-7*m)break;old=m;}free(g);}return L;}
void out(const char*nm){lam(80,1);double Z=0,n1=0,sl=0;double w[32]={0},a1[32]={0},a2[32]={0};
 for(int a=0;a<nr;a++){u S=reps[a];int c[32],pn[32];double f[32];int k=cells(S,c,f,pn);size_t n=walk(S);double tot=0;for(int i=0;i<k;i++)tot+=f[i]/z;double lw=l[S]*mul[a];
  for(size_t j=1;j<n;j++){double p=lw*W[j]*r[T[j]];double ad=tot;int side=0,nn=0;for(int i=0;i<k;i++)if((j>>i)&1){ad-=f[i]/z;side+=pn[i];nn++;}Z+=p;n1+=p*nn;sl+=p*side;w[nn]+=p;a1[nn]+=p*ad;a2[nn]+=p*ad*ad;}}
 double m=n1/Z,sc[2];int k0=(int)m;for(int e=0;e<2;e++){int k=k0+e;double v=a1[k]/w[k];sc[e]=sqrt(a2[k]/w[k]-v*v)/v;}double t=m-k0;
 printf("  A=%d R=%.4f %s z=%.4f | units %.3f filled %.3f | places/unit %.4f | adding scatter at typical size %.3f\n",A,Rr,nm,z,m,m/A,sl/n1,sc[0]*(1-t)+sc[1]*t);fflush(stdout);}
int main(int a,char**v){X=atoi(v[1]);Y=atoi(v[2]);A=X*Y;M=(size_t)1<<A;r=malloc(M*8);l=malloc(M*8);rep=malloc(M*4);reps=malloc(M*4);mul=malloc(M*4);
 for(int y=0;y<Y;y++)for(int x=0;x<X;x++){int i=site(x,y);P[i][0]=site(x-1,y);P[i][1]=site(x,y-1);P[i][2]=site(x+1,y+1);}
 memset(rep,0,M*4);for(size_t S=1;S<M;S++)if(!rep[S]){int c=0;for(int p=0;p<Y;p++)for(int q=0;q<X;q++){u t=sh(S,q,p);if(!rep[t]){rep[t]=S;c++;}}mul[nr]=c;reps[nr++]=S;}o=malloc(nr*8);
 double Rs[]={.95,.9906,1,1.0095,1.222,2},ze=.195;for(int q=0;q<6;q++){Rr=Rs[q];for(size_t S=0;S<M;S++)r[S]=l[S]=1;double p=0,Lp=0;z=ze;for(int i=0;i<7;i++){double L=lam(40,0);double s=i?(log(L)-log(Lp))/(z-p):8;if(fabs(log(L))<2e-5)break;p=z;Lp=L;z-=log(L)/s;}ze=z;out("edge");if(A<18||q==1||q==2||q==4){z=1;out("all ");}}return 0;}
