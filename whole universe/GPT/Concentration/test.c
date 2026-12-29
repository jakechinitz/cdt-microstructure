#include "rotate.c"
#include "read_seed.h"
int main(int argc,char**argv){
 assert(argc==4);init();FIX=10;loadweb(argv[1]);u64 x[2],y[2];digest(x);
 FILE*f=fopen(argv[2],"r");assert(f);int F[5],saved=0,shots=0,success=0,best=0;
 while(fscanf(f,"%d%d%d%d%d",F,F+1,F+2,F+3,F+4)==5){
  int h[5];memcpy(h,F,20);
  for(int a=0;a<5;a++)for(int b=0;b<a;b++){
    int k=0;for(int j=0;j<5;j++)if(j!=a&&j!=b)F[k++]=h[j];F[3]=h[a];F[4]=h[b];
    for(int shift=1;shift<=2;shift++){
      int deg=fnd(key(F,3))->c;shots++;
      if(twist(F,shift)){
        success++;assert(deg==fnd(key(F,3))->c&&wit_ok());int diff=last_delta;
        if(diff>best)best=diff;
        if(saved<2&&diff>=4){save2(argv[3],saved+1);saved++;}
        assert(twist(F,3-shift));assert(last_delta==diff);
      }
      digest(y);assert(x[0]==y[0]&&x[1]==y[1]&&wit_ok());
    }
  }
 }
 fclose(f);printf("%s,%d,%d,%d,%d,%ld,%ld\n",argv[3],shots,success,best,saved,shorter,longer);
}
