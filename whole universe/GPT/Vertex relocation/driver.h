int main(int argc,char**argv){
 assert(argc==7);
 char*name=argv[1];int seedR=atoi(argv[3]),runs=atoi(argv[4]),reps=atoi(argv[5]),mode=atoi(argv[6]);
 strictPeriod=FIX=0;paired=1;TG=1024;EPS=.02;
 s_[0]^=seedR*0x9e3779b97f4a7c15ULL;draw=seedR;
 readangle(1);assert(alpha==1.);K0=log(4.);K4=.8;
 for(int j=0;j<99;j++)R();init();loadweb(argv[2]);
 nv=0;for(int j=MV-1;j>=0;j--)if(!sn[j])vfre[nv++]=j;
 total=countpart(NULL,N4,1);correcting=1;events=NULL;batches=NULL;
 diag=openR(name,"geom",0);captureR(&tmp);save2(name,0);report_measure(0);
 for(int r=0;r<runs;r++){
    loadR(&tmp);double origin=phaseR(binsT);assert(fabs(origin-tmp.amp)<1.e-10);
    memset(rs,0,sizeof(rs));memset(hits,0,sizeof(hits));double t=clock();
    if(mode<0){
        for(int i=0;i<reps;i++)relocate(mode==-1);
    }else{
        for(int k=1;k<=reps;k+=2){
           sweepR(k);batch(k);sweepR(k+1);
           if((k+1)%10)continue;
           phaseR(binsT);
           for(int q=0;q<5000;q++)transferT(0);
           for(int q=0;q<14000;q++)transferS(0);
           if(mode)for(int q=0;q<100;q++)relocate(0);
        }
    }
    double dt=(clock()-t)/CLOCKS_PER_SEC;
    checkLabels();double now=phaseR(binsT);report_measure(r+1);
    double dist=1.e100;
    for(int j=0;j<10;j++){
       double dd=0;
       for(int i=0;i<10;i++){
         double u=(double)binsT[(i+j)%10]/N4-(double)tmp.v[i]/tmp.m;dd+=u*u;
       }
       dist=fmin(dd,dist);
    }
    printf("M,%d,%d,%d,%.9g,%.16g,%.16g,%.16g,%d,%d",r,mode,reps,dt,origin,now,dist,N4,N0);
    for(int j=0;j<8;j++)printf(",%ld",rs[j]);
    for(int j=0;j<10;j++)printf(",%d",binsT[j]);
    printf("\n");fflush(stdout);
    if(r==runs-1)save2(name,r+1);
 }
 fclose(diag);return 0;
}
