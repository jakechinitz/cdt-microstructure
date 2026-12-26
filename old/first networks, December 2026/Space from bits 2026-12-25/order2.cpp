#include <bits/stdc++.h>
using namespace std;typedef array<int,4> A4;int L=9,T=26;
struct W{vector<A4> out;};int id(int t,int a,int d,int e){return ((t*L+(a%L+L)%L)*L+(d%L+L)%L)*L+(e%L+L)%L;}
W native(){W w;for(int t=0;t<=T;t++)for(int a=0;a<L;a++)for(int d=0;d<L;d++)for(int e=0;e<L;e++){if(t==T)w.out.push_back({-1,-1,-1,-1});else w.out.push_back({id(t+1,a+1,d,e),id(t+1,a,d+1,e),id(t+1,a,d,e+1),id(t+1,a,d,e)});}return w;}
void copyj(W&w,int u0,int j){auto&o=w.out;if(o[u0][j]<0)return;unordered_map<int,int> y;vector<int> S{u0};y[u0]=0;for(size_t i=0;i<S.size();i++)for(int k=0;k<4;k++)if(k!=j){int q=o[S[i]][k];if(q>=0&&o[q][j]>=0&&!y.count(q)){y[q]=0;S.push_back(q);}}int b=o.size();for(size_t i=0;i<S.size();i++)y[S[i]]=b+i;for(int u:S){A4 n;for(int k=0;k<4;k++){int q=o[u][k];n[k]=k==j?q:(q>=0&&y.count(q)?y[q]:-1);}o.push_back(n);}for(int u:S)o[u][j]=y[u];}
void birth(W&w,int u,array<int,4> p){for(int j:p)copyj(w,u,j);}
// all four at once: the new events are the points with at least one doubled label
bool reach(W&w,int a,int b){vector<char> s(w.out.size(),0);vector<int> q{a};s[a]=1;for(size_t i=0;i<q.size();i++)for(int x:w.out[q[i]])if(x>=0&&!s[x]){s[x]=1;q.push_back(x);}return s[b];}
// compare; returns number of events (away from the cut-off top) that disagree
int differ(W&A,W&B,int&n){auto lev=[&](W&w){int N=w.out.size();vector<int> d(N,0),l(N,0),q;for(auto&o:w.out)for(int x:o)if(x>=0)d[x]++;for(int i=0;i<N;i++)if(!d[i])q.push_back(i);for(size_t h=0;h<q.size();h++)for(int x:w.out[q[h]])if(x>=0){l[x]=max(l[x],l[q[h]]+1);if(!--d[x])q.push_back(x);}return l;};
 auto la=lev(A),lb=lev(B);int Na=A.out.size();vector<A4> ia(Na,{-1,-1,-1,-1}),ib(B.out.size(),{-1,-1,-1,-1});for(int i=0;i<Na;i++)for(int k=0;k<4;k++)if(A.out[i][k]>=0)ia[A.out[i][k]][k]=i;for(int i=0;i<(int)B.out.size();i++)for(int k=0;k<4;k++)if(B.out[i][k]>=0)ib[B.out[i][k]][k]=i;
 vector<int> m(Na,-1),r(B.out.size(),-1),q;for(int i=0;i<L*L*L;i++){m[i]=i;r[i]=i;q.push_back(i);}int bad=0;n=0;int C=T-3;
 for(size_t h=0;h<q.size();h++){int a=q[h],b=m[a];if(la[a]>=C||lb[b]>=C)continue;n++;bool w=la[a]!=lb[b];for(int s=0;s<2;s++)for(int k=0;k<4;k++){int x=s?ia[a][k]:A.out[a][k],y=s?ib[b][k]:B.out[b][k];if(x<0&&y<0)continue;if(x<0||y<0){w=true;continue;}if(m[x]<0&&r[y]<0){m[x]=y;r[y]=x;q.push_back(x);}else if(m[x]!=y)w=true;}bad+=w;}return bad;}
int main(){mt19937 g(3);array<int,4> P{0,1,2,3};auto pick=[&]{return id(3+g()%8,g()%L,g()%L,g()%L);};
 for(int rel=0;rel<2;rel++){int same=0,tot=0;long bad=0,all=0;while(tot<(rel?100:300)){int a=pick(),b=pick();W w=native();bool r=a==b||reach(w,a,b)||reach(w,b,a);if(a==b||r!=(bool)rel)continue;W x=w,y=w;birth(x,a,P);birth(x,b,P);birth(y,b,P);birth(y,a,P);int n,d=differ(x,y,n);same+=d==0;bad+=d;all+=n;tot++;}printf("(%s) %s: identical in %d of %d pairs; events that disagree %.3f%%\n",rel?"b":"a",rel?"one can reach the other":"out of reach",same,tot,100.*bad/all);}
 {W w=native();int a=id(5,4,4,4);W x=w;birth(x,a,P);array<int,4> p=P;int same=0;long bad=0,all=0;do{W y=w;birth(y,a,p);int n,d=differ(x,y,n);same+=d==0;bad+=d;all+=n;}while(next_permutation(p.begin(),p.end()));printf("(c) family orders identical: %d of 24; disagree %.3f%%\n",same,100.*bad/all);}
 {int same=0,K=30;long bad=0,all=0;for(int z=0;z<K;z++){vector<int> B;for(int i=0;i<10;i++)B.push_back(pick());W x=native(),y=x;for(int b:B)birth(x,b,P);shuffle(B.begin(),B.end(),g);for(int b:B)birth(y,b,P);int n,d=differ(x,y,n);same+=d==0;bad+=d;all+=n;}printf("(d) ten births, shuffled: identical %d of %d; disagree %.3f%%\n",same,K,100.*bad/all);}
}
