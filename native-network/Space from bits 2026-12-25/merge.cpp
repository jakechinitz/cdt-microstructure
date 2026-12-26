#include <bits/stdc++.h>
using namespace std;typedef unsigned char u8;
struct G{uint64_t s;uint32_t operator()(){s^=s<<13;s^=s>>7;s^=s<<17;return s>>32;}double u(){return (*this)()*2.3283064365386963e-10;}};
int main(){setvbuf(stdout,0,_IOLBF,0);G g{88172645463325252ull};
 auto step=[&](int W,vector<u8>&A,vector<u8>&B,double r,int lo,int hi){ // A: 3 difference bits coming in
  long act=0;for(int x=lo;x<hi;x++)for(int y=lo;y<hi;y++){u8 d=A[x*W+y];if(!d)continue;act++;u8 o=0;for(int k=0;k<3;k++){int b=g.u()<r?(g()&1):(d>>k&1);o|=b<<k;}
   if(o&1)B[((x+1)%W)*W+y]|=1;if(o&2)B[x*W+(y+1)%W]|=2;if(o&4)B[x*W+y]|=4;}return act;};
 for(double r:{1.,.3,.1,.03}){int N=r==1?600:400,T=400,W=T+2;int a2=0,a4=0;double area=0,dens=0;for(int n=0;n<N;n++){vector<u8> A(W*W,0),B(W*W,0);A[0]=1+g()%7;long act=1;bool alive=true;for(int t=0;t<T&&alive;t++){fill(B.begin(),B.begin()+(size_t)min(W,t+3)*W,0);act=step(W,A,B,r,0,min(W-1,t+1));swap(A,B);alive=act>0;if(t==199&&alive)a2++;if(act>5000&&t<199){}}
   if(alive){a4++;area+=act;}
   if(n>=60&&r<1&&0)break;}
  printf("(a) r %.2f alive at 200: %.3f, at 400: %.3f; doubled places at 400 when alive: %.0f of %d in reach\n",r,(double)a2/N,(double)a4/N,a4?area/a4:0,T*(T+1)/2);}
 for(double r:{1.,.3})for(int W=2;W<=5;W++){int N=W<5?300:60;double s=0;int cut=0;for(int n=0;n<N;n++){vector<u8> A(W*W,7),B(W*W,0);long t=0;while(t<20000000/ N){fill(B.begin(),B.end(),0);if(!step(W,A,B,r,0,W))break;swap(A,B);t++;}s+=t;cut+=t>=20000000/N;}printf("(b) r %.1f patch %d wide: mean ticks until undone %.3g%s\n",r,W,s/N,cut?" (some cut off, true value larger)":"");}
 for(double r:{1.,.3,.1,.03}){int W=150;vector<u8> A(W*W,7),B(W*W,0);double s=0;int m=0;for(int t=0;t<900;t++){fill(B.begin(),B.end(),0);long a=step(W,A,B,r,0,W);swap(A,B);if(t>500){s+=a;m++;}}printf("(c) r %.2f merged places at any moment %.4f\n",r,1-s/m/W/W);}
 {int W=30;vector<u8> A(W*W,0),B(W*W,0);A[0]=1;long a=0;for(int t=0;t<2000;t++){fill(B.begin(),B.end(),0);a=step(W,A,B,0,0,W);swap(A,B);}printf("control r 0: one difference stays %ld after 2000 ticks\n",a);}
}
