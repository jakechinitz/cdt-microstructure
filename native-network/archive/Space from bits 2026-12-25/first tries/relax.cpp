#include "core.h"
// relax a web: file u e b sweeps(per cell, thousands) seed out geof prints
int main(int c,char**v){init(v[1]);loadw(v[2]);mu=atof(v[3]);wp=c>11?atof(v[11]):0;eps=atof(v[4]);bb=atof(v[5]);double per=atof(v[6])*1000;x[0]^=atoll(v[7])*0x9E3779B97F4A7C15ULL;for(int i=0;i<30;i++)r64();GEOF=atof(v[9]);int pp=atoi(v[10]);show("start");
 for(int k=1;k<=pp;k++){pr=ac=0;long m=per*2*n/pp;for(long i=0;i<m;i++)attempt();show(v[3]);}savew(v[8]);}
