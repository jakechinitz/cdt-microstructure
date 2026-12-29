static void screens(void){
 int bins[BINS]; phaseR(bins);
 counts orig=total;u64 pre[2],post[2];digest(pre);
 int n=0;for(int x=0;x<MV;x++)if(sn[x]>=1024)n++;
 fprintf(stderr,"points %d pieces %d high %d\n",N0,N4,n);
 printf("x,order,split,h,y,yorder,high,combined,neutral,plan,legal,mh\n");
 for(int x=0;x<MV;x++)if(sn[x]){
   int a=sn[x],neutral=0;
   for(int i=0;i<a;i++)neutral+=(sideC(st[x][i],x,1)==0);
   for(int s=0;s<2;s++)for(int h=-1;h<=1;h+=2){
     reset_();
     int y=s?vfre[nv-1]:only(x,h);
     int dy=y<0?0:sn[y],high=a>=1024||dy>=1024;
     int plan=s?plan_splitC(x,y,h):plan_joinC(x,y,h);
     int extra=plan&&(s?nn_>=1024:no>1024);
     int ok=0;double ratio=0;
     if(plan){
       Operation p={x,y,h,s,s?0:WW(x,y)};
       ok=change(p,0);ratio=lastRatio;
       if(ok){
          assert(change(p,1));
          assert(lastRatio>0&&fabs(ratio*lastRatio-1.)<1.e-7);
          assert(!memcmp(&orig,&total,sizeof(total)));
       }
     }
     printf("%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.14g\n",x,a,s,h,y,dy,high,extra,neutral,plan,ok,ok?fmin(1.,ratio):0.);
   }
 }
 reset_();phaseR(bins);digest(post);assert(!memcmp(pre,post,16)&&!memcmp(&orig,&total,sizeof(total)));
}
