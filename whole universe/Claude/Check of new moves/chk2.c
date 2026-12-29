#include "mix.c"
int main(int a,char**v){FIX=6;TG=220;s_[0]^=atol(v[1])*0x9e3779b97f4a7c15ULL;int nw_=atoi(v[2]);double secs=atof(v[3]);double sw_=a>4?atof(v[4]):1e9;int only=a>5?atoi(v[5]):0;EPS=.0005;for(int i=0;i<99;i++)R();init();seed(FIX,0);if(!has_loop())return 5;K0=log(4.);K4=.8;
 clock_t t0=clock();double S[20][4]={{0}};long n[20]={0},t=0;
 while(1){double e=(double)(clock()-t0)/CLOCKS_PER_SEC;if(e>=secs)break;for(int j=0;j<TG*4;j++){int r=RI(48);if(r<4)tent_step();else if(nw_&&e<sw_&&r<28)extra(only?only:1+(r&1));else step();}t++;
  if(e<secs*.1)continue;int b=(int)((e-secs*.1)/(secs*.9)*20);if(b>19)b=19;int mx=0,mm=0;for(int i=0;i<MV;i++)if(sn[i]>mx)mx=sn[i];for(int i=0;i<N4;i++)mm+=mismatch(C[alive[i]]);S[b][0]+=N4;S[b][1]+=N0;S[b][2]+=(double)mx/N4;S[b][3]+=(double)mm/N4;n[b]++;}
 if(sw_<1e8){printf("seed %s, new moves until %.0f s, then old only. mismatch / points by twentieth:\n  ",v[1],sw_);for(int b=0;b<20;b++)printf(" %.2f/%.0f",S[b][3]/n[b],S[b][1]/n[b]);printf("\n");return 0;}
 printf("only %d ",only);printf("%s seed %s:",nw_?"NEW":"OLD",v[1]);for(int q=0;q<4;q++){double m=0,s=0;for(int b=0;b<20;b++)m+=S[b][q]/n[b]/20;for(int b=0;b<20;b++)s+=pow(S[b][q]/n[b]-m,2);printf("  %.4f +- %.4f",m,sqrt(s/19/20));}printf("  | looks %ld, trades %d+%d blocks %d\n",t,ny[0],ny[1],ny[2]);return 0;}
