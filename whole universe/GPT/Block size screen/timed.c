#include "../Local mixing/mix.c"
#include "../Concentration/read_seed.h"
int main(int argc,char**argv){
 assert(argc==10);
 FIX=10;TG=atoi(argv[1]);int p=atoi(argv[2]),rng=atoi(argv[3]),budget=atoi(argv[4]),nb=atoi(argv[5]),period=atoi(argv[6]);
 int save=atoi(argv[8]);assert(nb>=1&&nb<=32);
 s_[0]^=rng*0x9e3779b97f4a7c15ULL;draw=rng;
 EPS=.0005;for(int j=0;j<99;j++)R();init();
 if(p<0){loadweb(argv[9]);nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;}
 else seed(FIX,p);
 assert(has_loop() && nv+N0==MV);
 K0=log(4.);K4=.8;long long acc=0;
 puts("sweep,N4,N0,peak,top,share,density,concentration,distance,noninteger,accepted,splits,merges,sreject,mreject,ordinary_long,ordinary_short");
 measure2(0,0);if(save)save2(argv[7],0);
 int i=0;clock_t start=clock();double elapsed=0.;
 do{
  for(int t=0;t<period;t++){
   for(int j=0;j<TG;j++){
    int r=RI(48);
    acc+=r<4?tent_step():r<8?extra(1):r<8+nb?extra(2):step();
   }
   i++;
  }
  measure2(i,acc);
  elapsed=(double)(clock()-start)/CLOCKS_PER_SEC;
  fprintf(stderr,"%d,%.5f,%d,%d,%d,%d\n",i,elapsed,na[2],ny[2],changed[2],dn[2]);
 }while(budget>0?elapsed<budget:i< -budget);
 if(save)save2(argv[7],i);
}
