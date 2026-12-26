#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int n,S,K,no=0;int (*of)[8];int *tab;/* index by sorted offsets via map */
static long key(const int*o){long k=0;for(int i=0;i<n;i++)k=k*(S+1)+o[i];return k;}
static void rec(int*o,int p,int mx){if(p==n-1){o[p]=0;memcpy(of[no],o,sizeof(int)*8);tab[key(o)]=no++;return;}for(int x=mx;x>=0;x--){o[p]=x;rec(o,p+1,x);}}
int main(int a,char**v){n=atoi(v[1]);S=atoi(v[2]);K=atoi(v[3]);double r=atof(v[4]);int mv=atoi(v[5]);int nw=a-6;int ev=getenv("EVEN")!=0;double c=1,h=ev?1:1/(c+(n-1)/2.),w=2*sqrt(1-r*r);
 long tk=1;for(int i=0;i<n;i++)tk*=S+1;tab=malloc(tk*4);memset(tab,-1,tk*4);of=malloc(sizeof(int)*8*2000000);int o[8]={0};rec(o,0,S);
 // moves up from offsets j: target offset index, shift of min, factor base: strength=(m+o+1)*cf
 int *mt=malloc(no*n*4),*sh=malloc(no*n*4),*ho=malloc(no*n*4),*nm=calloc(no,4);double*hb=malloc((long)no*n*8),*cf=malloc((long)no*n*8),*lm=malloc(no*8),*dsl=malloc(no*8),*so=malloc(no*8);
 for(int j=0;j<no;j++){double f=lgamma(n+1);int run=1;for(int i=1;i<=n;i++){if(i<n&&of[j][i]==of[j][i-1])run++;else{f-=lgamma(run+1);run=1;}}lm[j]=f;double s=0,t=0;for(int i=0;i<n;i++){t+=of[j][i];for(int k=0;k<i;k++)s+=of[j][k]-of[j][i];}dsl[j]=s/(n-1);so[j]=t;}

 double *d0=calloc(no,8),*d1=calloc(no,8);/* row sum = d0 + d1*m */
 for(int j=0;j<no;j++)for(int i=0;i<n;i++){int*q=of[j];int hi=0;for(int k=0;k<n;k++)hi+=q[k]>q[i];if(ev)hi=0;double s=h*(c+hi);d0[j]+=s*(q[i]+1);d1[j]+=s;/* down */int h2=0;for(int k=0;k<n;k++)if(k!=i)h2+=q[k]>q[i]-1;if(ev)h2=0;s=h*(c+h2);d0[j]+=s*q[i];d1[j]+=s;
   if(i&&q[i]==q[i-1])continue;int cnt=0;for(int k=0;k<n;k++)cnt+=q[k]==q[i];int t[8]={0};memcpy(t,q,sizeof(int)*n);t[i]++;int mn=t[0];for(int k=0;k<n;k++)if(t[k]<mn)mn=t[k];for(int k=0;k<n;k++)t[k]-=mn;for(int x=1;x<n;x++)for(int y=x;y&&t[y]>t[y-1];y--){int z=t[y];t[y]=t[y-1];t[y-1]=z;}if(t[0]>S)continue;int g=tab[key(t)];int e=j*n+nm[j]++;mt[e]=g;sh[e]=mn;ho[e]=q[i];{double b=q[i]+1;for(int k=0;k<n;k++)if(k!=i)b+=.5*(q[k]<q[i]+1?q[k]:q[i]+1);cf[e]=cnt*h*(1+(n-1)/2.)*exp((lm[j]-lm[g])/2);hb[e]=b/(1+(n-1)/2.);}}
 double*x=malloc(no*8),*y=malloc(no*8);for(int a_=6;a_<a;a_++){double V=atof(v[a_]),sh_=2*V+4*n,la=0;for(int j=0;j<no;j++)x[j]=exp(lm[j]/2-.5*dsl[j]);int it;for(it=0;it<200000;it++){for(int j=0;j<no;j++)y[j]=sh_*x[j];for(int j=0;j<no;j++)for(int e=j*n;e<j*n+nm[j];e++){double w=cf[e]*((V-.5-so[j])/n+hb[e]);if(w<0)w=0;y[j]+=w*x[mt[e]];y[mt[e]]+=w*x[j];}double q=0;for(int j=0;j<no;j++)q+=y[j]*y[j];q=sqrt(q);for(int j=0;j<no;j++)x[j]=y[j]/q;if(fabs(q-la)<1e-11*q){break;}la=q;}
  double li=0,wd=0;for(int j=0;j<no;j++){if(of[j][0]==S)li+=x[j]*x[j];wd+=x[j]*x[j]*dsl[j]*2/n;}printf("%d %d %g %.6f %.2e %.3f %d\n",n,S,V,la-sh_,li,wd,it);fflush(stdout);}
 return 0;}
