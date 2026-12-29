static double harmonic(int*v,int n){
 double x=0,y=0;for(int j=0;j<10;j++){double a=j*2*acos(-1.)/10;x+=v[j]*cos(a);y+=v[j]*sin(a);}
 return hypot(x,y)/n;
}
static void auditOutput(char *name,int sw){
 save2(name,sw);report_measure(sw);fflush(diag);
}
int main(int argc,char**argv){
 assert(argc==7);
 char*name=argv[1];int seedR=atoi(argv[3]),runs=atoi(argv[4]),reps=atoi(argv[5]),mode=atoi(argv[6]);
 strictPeriod=FIX=0;paired=1;TG=1024;
 s_[0]^=seedR*0x9e3779b97f4a7c15ULL;draw=seedR;EPS=.02;
 readangle(1);assert(alpha==1.);K0=log(4.);K4=.8;
 for(int j=0;j<99;j++)R();init();loadweb(argv[2]);
 nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;
 total=countpart(NULL,N4,1);correcting=1;events=NULL;batches=NULL;
 diag=openR(name,"geom",0);
 captureR(&tmp);auditOutput(name,0);
 for(int r=0;r<runs;r++){
    loadR(&tmp);
    double origin=phaseR(binsT);assert(fabs(origin-tmp.amp)<1.e-10);
    memset(hits,0,sizeof(hits));double t=clock();
    if(mode==0){
       for(int k=1;k<=reps;k+=2){sweepR(k);batch(k);sweepR(k+1);}
    }else{
       for(int k=0;k<reps;k++)couple(mode==-1);
    }
    double dt=(clock()-t)/CLOCKS_PER_SEC;
    if(mode){
       assert(N0==tmp.n&&N4==tmp.m);checkLabels();
    }else phaseR(binsT);
    report_measure(r+1);
    int profiles[10]={0};
    for(int i=0;i<N4;i++){
       int c=alive[i],g[5],q=0;assert(signs(C[c],g));
       for(int j=0;j<5;j++)q+=g[j]<0;
       if(q==1)profiles[interval[c]]++;
    }
    printf("P,%d",r);for(int j=0;j<10;j++)printf(",%d",profiles[j]);printf("\n");
    double dist=1.e100;
    for(int j=0;j<10;j++){
       double dd=0;
       for(int i=0;i<10;i++){
         double u=(double)binsT[(i+j)%10]/N4-(double)tmp.v[i]/tmp.m;dd+=u*u;
       }
       dist=fmin(dd,dist);
    }
    printf("M,%d,%d,%d,%.9g,%.16g,%.16g,%.16g,%d,%d",r,mode,reps,dt,origin,harmonic(binsT,N4),dist,N4,N0);
    for(int j=0;j<8;j++)printf(",%ld",hits[j]);
    for(int j=0;j<10;j++)printf(",%d",binsT[j]);
    printf("\n");fflush(stdout);
    if(r==runs-1)save2(name,r+1);
 }
 fclose(diag);return 0;
}
