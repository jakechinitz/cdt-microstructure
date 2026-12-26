#include <bits/stdc++.h>
using namespace std;mt19937_64 g(5);
int main(){for(double h:{.004,.0015}){binomial_distribution<int> B;int X=(int)(1/h);vector<int>xs;for(double f:{.2,.3,.4,.5,.6,.7,.8,.9})xs.push_back(f*X);printf("h %.3f horizon %d steps | x: share counted / h^2x^2\n",h,X);int reps=200000;vector<double>T(xs.size()+1,0);
  // time spent there and back between neighbouring mirrors
  auto trip=[&](int x0){double s=0;for(int r=0;r<reps/4;r++){double x=0;int t=0;while(x<x0&&t<100000){int k=x>0?binomial_distribution<int>((int)x,h)(g):0;x+=1+k;t++;}double over=x-x0;s+=t-over/(1+h*x0);x=x0;while(x>0&&t<100000){int k=binomial_distribution<int>((int)x,h)(g);x+=k-1;t++;}s+=t-0;s-=0;s-=0;T[0]+=0;
     s-=0;}return s/(reps/4);};
  // separate averages for out and back
  auto leg=[&](int a,int b,int dir){double s=0;long lost=0;for(int r=0;r<6000;r++){int x=dir>0?a:b;int t=0;while((dir>0?x<b:x>a)&&t<40000){int k=x>0?binomial_distribution<int>(x,h)(g):0;x+=dir+k;t++;if(dir<0&&x>3*X){t=40000;}}if(t>=40000){lost++;continue;}double c=t;if(dir>0)c-=(x-b)/(1+h*b);s+=c;}return s/(6000-lost);};
  for(int x:xs){int w=max(2,(int)(.04*X));double out=leg(x-w,x+w,1),in=leg(x-w,x+w,-1);double rate=2*2*w/(out+in);printf("  %d: %.3f / %.3f\n",x,1-rate,h*h*x*x);}
  for(double f:{.8,1.2,1.5}){int x0=f*X,ret=0;for(int r=0;r<300;r++){int x=x0,t=0;while(x>0&&x<6*X&&t<5000){x+=binomial_distribution<int>(x,h)(g)-1;t++;}ret+=x<=0;}printf("  start %.1f of the horizon: signals that come home %.3f\n",f,ret/300.);}}}
