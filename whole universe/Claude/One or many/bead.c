#include "mix.c"
int main(int a,char**v){FIX=10;TG=atoi(v[1]);int p=atoi(v[2]);s_[0]^=atol(v[3])*0x9e3779b97f4a7c15ULL;double secs=atof(v[4]);EPS=.0005;for(int i=0;i<99;i++)R();init();seed(FIX,p);if(!has_loop())return 5;K0=log(4.);K4=.8;clock_t t0=clock();long sw=0;
 for(int q=0;q<=4;q++){while((double)(clock()-t0)/CLOCKS_PER_SEC<secs*q/4){for(int j=0;j<TG;j++){int r=RI(48);if(r<4)tent_step();else if(r<8)extra(1);else if(r<11)extra(2);else step();}sw++;}
  int mx=0,mm=0;for(int i=0;i<MV;i++)if(sn[i]>mx)mx=sn[i];for(int i=0;i<N4;i++)mm+=mismatch(C[alive[i]]);char f[99];sprintf(f,"%s_%d.txt",v[5],q);remove(f);dump(f);printf("%s sweep %ld pieces %d points %d busiest %.3f mismatch %.2f\n",f,sw,N4,N0,(double)mx/N4,(double)mm/N4);fflush(stdout);}return 0;}
