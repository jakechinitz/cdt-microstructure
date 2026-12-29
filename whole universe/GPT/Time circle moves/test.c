#include "move.h"
int main(int argc,char**argv){
 init();K0=log(4);K4=.8;TG=80;EPS=.0005;int side=atoi(argv[1]);char fn[256];
 seed(4);
 for(int k=0;k<=10;k++){
  if(k>0){
   reset_();int x=k<=5?k-1:10-k;
   int yes=k<=5?split_(x,x+20,side,1):merge_(x,1);
   if(!yes){printf("FAILED %d n=%d ->%d\n",k,no,nn_);return 3;}
   printf("%d N4 %d N0 %d cut %d ratio %.16g\n",k,N4,N0,lastCut,lastA);
  }
  sprintf(fn,"%s_%d.txt",argv[2],k);dump(fn);
 }
 return 0;
}
