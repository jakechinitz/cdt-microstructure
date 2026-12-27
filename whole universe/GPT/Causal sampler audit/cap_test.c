#define TESTMAIN
#ifdef BEFORE
#include "u_received.c"
#else
#include "u_checked.c"
#endif
#include "cap.h"
static int checkall(void){
 np=0;int g[5];for(int i=0;i<N4;i++){int id=alive[i];if(!signs(C[id],g)||!touched(&C[id],1))return 0;}return 1;
}
int main(void){
 init();
 for(unsigned i=0;i<sizeof(start)/20;i++){
  np=0;for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){
   int x=start[i][a],y=start[i][b],u=x/13,v=y/13;setp(x,y,u==v?0:v==(u+1)%4?1:-1);
  }addc(start[i]);
 }
 int valid0=checkall();
 int seen[52]={0};for(int i=0;i<20;i++)for(int j=0;j<5;j++)seen[before[i][j]]=1;
 for(int i=0;i<52;i++)if(seen[i])setp(52,i,i==0?-1:i==13?1:0);
 no=20;nn_=40;memcpy(old_,before,sizeof before);memcpy(nw,after,sizeof after);
 int up=doit(1.),valid1=checkall();
 if(!valid0||!up||!valid1)return 4;
 no=40;nn_=20;memcpy(old_,after,sizeof after);memcpy(nw,before,sizeof before);setp(0,13,1);
 int down=doit(1.),valid2=checkall();
 printf("initial=%d split=%d valid_after=%d inverse=%d valid_final=%d N4=%d N0=%d\n",valid0,up,valid1,down,valid2,N4,N0);
 if(down){
  for(unsigned i=0;i<sizeof(start)/20;i++){int cs[2];if(star(start[i],5,cs,2)!=1)return 5;
  for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){int x=start[i][a],y=start[i][b],u=x/13,v=y/13;
    if(raw(x,y)!=(u==v?0:v==(u+1)%4?1:-1))return 6;}}
  puts("all original simplices and arrow labels restored");
 }
 return 0;
}
