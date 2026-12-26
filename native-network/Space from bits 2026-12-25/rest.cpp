#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;int main(){mt19937_64 g(5);uniform_real_distribution<double> U(0,1);double r=1/sqrt(3.);double d[4][3]={{r,r,r},{r,-r,-r},{-r,r,-r},{-r,-r,r}};
 // (a) one birth: new events of the web are those with a doubled label; positions from labels
 for(int t:{12,24,48}){long all=0,outl=0;double far=0;for(int a=0;a<=t;a++)for(int b=0;b+a<=t;b++)for(int c=0;a+b+c<=t;c++){int x[4]={a,b,c,t-a-b-c};double q=0;for(int k=0;k<3;k++){double s=0;for(int i=0;i<4;i++)s+=x[i]*d[i][k];q+=s*s;}q=sqrt(q);all++;outl+=q>t/3.;far=max(far,q);}printf("(a) tick %d: cells touched %ld, outside light %.3f, farthest %.0f against light %.1f\n",t,all,(double)outl/all,far,t/3.);}
 // (b) build piles by the corrected rule: height of a pile = number of births in the sheet that reach the place, births only above the tilted now. direct count in the lattice, many trials
 double s=30,b=2e-4;struct V{const char*n;double v,x,y,z;};double e=r;for(V w:{V{"at rest",0,0,0,1},V{"along a link",.1,e,e,e},V{"along a link",.2,e,e,e},V{"along a link",.28,e,e,e},V{"against a link",.2,-e,-e,-e},V{"against a link",.28,-e,-e,-e},V{"across (axis)",.2,1,0,0},V{"across (axis)",.28,1,0,0}}){
  double gm=1/sqrt(1-w.v*w.v),c[4],P=1;for(int i=0;i<4;i++){c[i]=gm*(1+3*w.v*(w.x*d[i][0]+w.y*d[i][1]+w.z*d[i][2]));P*=c[i];}
  // place p straight above the now along the mover's own path: height c.p = 4 s (4 = height gained per 4 ticks at rest)
  double sum=0;double each[4];for(int i=0;i<4;i++){double top=4*s/4*1.0*4/4;(void)top;int k[3],n=0;for(int j=0;j<4;j++)if(j!=i)k[n++]=j;long cnt=0;double S=s;for(int a=0;a*c[k[0]]<=S;a++)for(int q=0;a*c[k[0]]+q*c[k[1]]<=S;q++)cnt+=(long)floor((S-a*c[k[0]]-q*c[k[1]])/c[k[2]])+1;
   // cnt events of this sheet lie in the past of the place and above the now: draw births on them
   poisson_distribution<long> Po(cnt*b);double m=0;for(int z=0;z<4000;z++)m+=Po(g);each[i]=m/4000;sum+=each[i]/4;}
  static double base=sum;printf("(b) %-15s v %.2f: copies per sheet at the same own-time: mean %.3f = %.2f x rest | by family %.2f %.2f %.2f %.2f | paper %.2f\n",w.n,w.v,sum,sum/base,each[0],each[1],each[2],each[3],(c[0]+c[1]+c[2]+c[3])/4/P);}
}
