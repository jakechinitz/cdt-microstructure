#include <math.h>
#include <stdint.h>
static uint64_t s=88172645463325252ULL;static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
/* cf: cell faces (n,4); fc: face->2 cells (m,2); fp: position in cell (m,2); lay per cell; out: mean E per layer */
void run(int n,int m,int*cf,int*fc,int*fp,int*lay,int8_t*x,double*E,double beta,int therm,int meas,double*out){
 static const int st[4]={343,49,7,1};static double B[2401];for(int i=0;i<2401;i++)B[i]=exp(-beta*E[i]);
 for(int it=0;it<therm+meas;it++){
  for(int f=0;f<m;f++){double w[7],t=0;int id[2];for(int k=0;k<2;k++){int c=fc[2*f+k],q=0;for(int j=0;j<4;j++)if(j!=fp[2*f+k])q+=st[j]*x[cf[4*c+j]];id[k]=q;}
   int a=st[fp[2*f]],b=st[fp[2*f+1]];for(int v=0;v<7;v++){t+=B[id[0]+a*v]*B[id[1]+b*v];w[v]=t;}
   double u=U()*t;int v=0;while(v<6&&w[v]<u)v++;x[f]=v;}
  if(it>=therm)for(int c=0;c<n;c++){int q=0;for(int j=0;j<4;j++)q+=st[j]*x[cf[4*c+j]];out[lay[c]]+=E[q]/meas;}
 }}
