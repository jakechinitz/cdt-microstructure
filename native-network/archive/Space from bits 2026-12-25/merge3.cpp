#include <bits/stdc++.h>
using namespace std;typedef unsigned char u8;struct G{uint64_t s;uint32_t operator()(){s^=s<<13;s^=s>>7;s^=s<<17;return s>>32;}double u(){return (*this)()*2.3283064365386963e-10;}};
int main(){setvbuf(stdout,0,_IOLBF,0);G g{88172645463325252ull};
 auto step=[&](int W,vector<u8>&A,vector<u8>&B,double r,double mu){long act=0;fill(B.begin(),B.end(),0);for(int x=0;x<W;x++)for(int y=0;y<W;y++){u8 d=A[x*W+y];
   bool two=d&7;if(!two&&(d&8))two=g.u()>=mu; // d&8: some incoming link comes from a pair still two; equal contents, merging taken with chance mu
   if(!two)continue;act++;u8 o=0;for(int k=0;k<3;k++){int b=g.u()<r?(g()&1):(d>>k&1);o|=b<<k;}B[((x+1)%W)*W+y]|=(o&1)|8;B[x*W+(y+1)%W]|=(o&2)|8;B[x*W+y]|=(o&4)|8;}return act;};
 for(int W=2;W<=5;W++){vector<u8> A(W*W),B(W*W);long ticks=0,un=0;long lim=40000000/(W*W);fill(A.begin(),A.end(),15);while(ticks<lim){ticks++;if(!step(W,A,B,1,1)){un++;fill(A.begin(),A.end(),15);}else swap(A,B);}printf("(b) patch %d wide: undone %ld times in %ld ticks, about one in %.3g ticks\n",W,un,ticks,(double)ticks/max(un,1L));}
 for(double mu:{1.,.1,.01,.001}){int W=100;vector<u8> A(W*W,15),B(W*W);double s=0;int m=0;for(int t=0;t<700;t++){long a=step(W,A,B,1,mu);swap(A,B);if(t>100){s+=a;m++;}}printf("(c') merging taken with chance %.3f: merged places %.5f\n",mu,1-s/m/W/W);}}
