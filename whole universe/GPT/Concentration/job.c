#include "rotate.c"
int main(int argc,char**argv){
 assert(argc==8);
 FIX=10;TG=atoi(argv[1]);int p=atoi(argv[2]),rng=atoi(argv[3]),sw=atoi(argv[4]),pre=atoi(argv[5]),period=atoi(argv[6]);
 s_[0]^=rng*0x9e3779b97f4a7c15ULL;draw=rng;
 EPS=.0005;for(int j=0;j<99;j++)R();init();seed(FIX,p);
 assert(has_loop());
 K0=3.2;K4=1.1;
 for(int i=0;i<pre;i++)for(int j=0;j<TG;j++)step();
 K0=log(4.);K4=.8;long long acc=0;
 puts("sweep,N4,N0,peak,top,share,density,concentration,distance,noninteger,accepted,splits,merges,sreject,mreject,ordinary_long,ordinary_short");
 measure2(0,0);save2(argv[7],0);
 for(int i=1;i<=sw;i++){
  for(int j=0;j<TG;j++){
   int r=RI(96);
   acc+=r<8?tent_step():r<16?extra(1):r<18?extra(2):r==18?rotate_step():step();
  }
  if(i%20==0){
   measure2(i,acc);
   fprintf(stderr,"%d,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%d,%ld,%ld,%ld\n",i,calls,found,eligible,legal,shorter,longer,yes,affected,delta,inc,dec);
  }
  if(i%period==0)save2(argv[7],i);
 }
}
