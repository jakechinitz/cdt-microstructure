#define TESTMAIN
#ifdef BEFORE
#include "hook_original.c"
#else
#include "hook_fixed.c"
#endif
#include "sites.h"
// Keep exactly the seed and its 51 oriented placements. Other steps are self-loops.
static int state,site;
static long long steps[18],entries[18],stale;
static int same(int(*p)[5],int n,const int *want,int m){
 for(int i=0;i<n;i++){int a=0;for(int j=0;j<5;j++){int v=p[i][j];if(v>=15&&v!=m)return 0;a|=1<<(v==m?15:v);}
  int found=0;for(int j=0;j<n;j++)found|=want[j]==a;if(!found)return 0;}
 return 1;
}
static int test_accept(double ratio){
 if(!state){
  if(!((no==2&&nn_==4&&np==1)||(no==4&&nn_==8&&np==6)))return 0;
  int m=no==4?pe[0][0]:-1;
  if(!doit(ratio))return 0;
  for(unsigned j=0;j<sizeof choices/sizeof choices[0];j++){
   const int *r=choices[j];
   if(no==r[1]&&same(old_,no,r+2,m)&&same(nw,nn_,r+6,m)){
    state=r[0];site=j;entries[state]++;return 1;
   }
  }
  fprintf(stderr,"unexpected accepted forward\n");exit(3);
 }
 const int*r=choices[site];
 if(nn_!=r[1]||no!=2*r[1])return 0;
 // An inverse must restore the original two or four simplices and the original edge sign.
 if(!same(nw,nn_,r+2,-1))return 0;
 if(nn_==4){
   if(np!=1)return 0;
   int a=pe[0][0]/5,b=pe[0][1]/5;
   if(pe[0][2]!=(a==b?0:b==(a+1)%3?1:-1))return 0;
 }
 if(!doit(ratio))return 0;
 state=0;entries[0]++;return 1;
}
int main(int argc,char**argv){
 long long count=atoll(argv[1]);s_[0]^=atol(argv[2])*0x9e3779b97f4a7c15ULL;
 for(int i=0;i<99;i++)R();
 init();seed(3);K0=log(4.);K4=EPS=0;MAXN=64;
 for(long long t=-10000;t<count;t++){
   step();if(t>=0){steps[state]++;stale+=np!=0;}
 }
 printf("id,visits,entries\n");
 for(int i=0;i<18;i++)printf("%d,%lld,%lld\n",i,steps[i],entries[i]);
 fprintf(stderr,"uncleared %lld\n",stale);
}
