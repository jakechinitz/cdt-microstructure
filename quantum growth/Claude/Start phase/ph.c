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
 long M=(long)no*K;double*dg=malloc(M*8);double lo=0,hi=0;for(int m=0;m<K;m++)for(int j=0;j<no;j++){double V=n*m+so[j],D=d0[j]+d1[j]*m-(m==0?0:0);if(m==0){D=0;for(int i=0;i<n;i++){int*q=of[j];int H=0,h2=0;for(int k=0;k<n;k++){H+=q[k]>q[i];if(k!=i)h2+=q[k]>q[i]-1;}if(ev)H=h2=0;D+=h*(c+H)*(q[i]+1)+(q[i]?h*(c+h2)*q[i]:0);}}
   D=2*V+2*n;double x=mv?-D+2*(1-r)*V:-2*r*V;dg[(long)m*no+j]=x;if(x-D<lo)lo=x-D;if(x+D>hi)hi=x+D;}
 double cc=(lo+hi)/2,ss=(hi-lo)/2*1.02;double*X=calloc(2*M,8),*A=malloc(16*M),*B=malloc(16*M),*T=malloc(16*M),*O=malloc(16*M);
 #define MUL(in,out) {for(long i=0;i<M;i++){out[2*i]=(dg[i]-cc)*in[2*i];out[2*i+1]=(dg[i]-cc)*in[2*i+1];}for(int m=0;m<K;m++)for(int j=0;j<no;j++){long i=(long)m*no+j;for(int e=j*n;e<j*n+nm[j];e++){int m2=m+sh[e];if(m2>=K)continue;long g=(long)m2*no+mt[e];double w_=cf[e]*(m+hb[e]);out[2*i]-=w_*in[2*g];out[2*i+1]-=w_*in[2*g+1];out[2*g]-=w_*in[2*i];out[2*g+1]-=w_*in[2*i+1];}}for(long i=0;i<2*M;i++)out[i]/=ss;}
 printf("lines %d S %d K %d r %.2f %s states %ld:",n,S,K,r,mv?"move":"price",M);{int V0=atoi(getenv("V0")),W=atoi(getenv("W"));double*sg=malloc(M*8);double c2=cc,s2=ss;
 #define Vt(i) (n*(int)((i)/no)+(int)so[(i)%no])
 // power steps on (A + shift) inside the window
 double top=4*(V0+W+3.*n);cc=0;ss=1;double*dk=malloc(M*8);memcpy(dk,dg,M*8);for(long i=0;i<M;i++){int V=(n*(int)((i)/no)+(int)so[(i)%no]);dg[i]=-top;sg[i]=abs(V-V0)<=W;X[2*i]=sg[i]*exp(lm[i%no]/2-.15*dsl[i%no])*cos(1.5707963*(V-V0)/(W+1.));X[2*i+1]=0;}
 double lam=0;int it;for(it=0;it<1500;it++){MUL(X,O);double nn=0;for(long i=0;i<M;i++){O[2*i]*=sg[i];O[2*i+1]=0;nn+=O[2*i]*O[2*i];}nn=sqrt(nn);for(long i=0;i<M;i++){X[2*i]=O[2*i]/nn;X[2*i+1]=0;}if(fabs(nn-lam)<1e-8*nn)break;lam=nn;}
 for(long i=0;i<M;i++){if((Vt(i)&1)&&!getenv("POS"))X[2*i]=-X[2*i];}if(getenv("ROUGH")){double kp=atof(getenv("ROUGH")),nn=0;for(long i=0;i<M;i++){X[2*i]=exp(lm[i%no]/2-Vt(i)/kp);X[2*i+1]=0;nn+=X[2*i]*X[2*i];}nn=sqrt(nn);for(long i=0;i<M;i++)X[2*i]/=nn;}if(getenv("BARE")){memset(X,0,16*M);X[2*(long)tab[0]]=1;}memcpy(dg,dk,M*8);cc=c2;ss=s2;printf(" [top of A %.2f of 2gV %d, %d steps]",lam-top,2*V0,it);
 double V=0,D=0,E=0;for(long i=0;i<M;i++){double p=X[2*i]*X[2*i];V+=p*Vt(i);D+=p*dsl[i%no];if(of[i%no][0]==S)E+=p;}printf(" start %.2f split %.3f limit %.0e",V/n,D/V,E);}double pt=0,prev=0;
 for(int e=0;e<nw;e++){double wt=atof(v[6+e]);double z=ss*(wt-pt)/w;int KK=z+12*cbrt(z)+20;double*J=malloc((KK+2)*8);{double jp=0,jc=1e-300,sum=0;for(int k=KK+41;k>0;k--){double jm=2*k/z*jc-jp;jp=jc;jc=jm;if(k-1<=KK)J[k-1]=jc;if(((k-1)&1)==0)sum+=(k-1?2:1)*jc;if(fabs(jc)>1e200){jc*=1e-200;jp*=1e-200;sum*=1e-200;for(int i=k-1;i<=KK;i++)J[i]*=1e-200;}}for(int i=0;i<=KK;i++)J[i]/=sum;}
  memcpy(A,X,16*M);MUL(A,B);for(long i=0;i<M;i++){O[2*i]=J[0]*A[2*i]+2*J[1]*B[2*i+1];O[2*i+1]=J[0]*A[2*i+1]-2*J[1]*B[2*i];}
  for(int k=2;k<=KK;k++){MUL(B,T);double g=2*J[k];int m=k&3;if(!(m&1)){if(m)g=-g;for(long i=0;i<2*M;i++){T[i]=2*T[i]-A[i];O[i]+=g*T[i];}}else{if(m==3)g=-g;for(long i=0;i<M;i++){T[2*i]=2*T[2*i]-A[2*i];T[2*i+1]=2*T[2*i+1]-A[2*i+1];O[2*i]+=g*T[2*i+1];O[2*i+1]-=g*T[2*i];}}double*q=A;A=B;B=T;T=q;}
  free(J);memcpy(X,O,16*M);double N=0,V=0,D=0,E=0,F=0;for(int m=0;m<K;m++)for(int j=0;j<no;j++){long i=(long)m*no+j;double p=X[2*i]*X[2*i]+X[2*i+1]*X[2*i+1];N+=p;V+=p*(n*m+so[j]);D+=p*dsl[j];if(of[j][0]==S)E+=p;if(m>.93*K)F+=p;}
  printf(" | %.1f: %.3f split %.3f",wt,V/n,D/V);if(e)printf(" rate %.2f",log(V/prev)/(wt-pt));if(e==nw-1)printf(" | at limit %.0e top %.0e norm %.0e",E,F,N-1);prev=V;pt=wt;fflush(stdout);}
 printf("\n");return 0;}
