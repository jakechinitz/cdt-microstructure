/* Test only. Start from an archived 10-layer web. Subdivide a pure
   spatial tetrahedron with x as apex, leaving the separator unchanged. */
static int find_tip(int x,Patch *p){
 for(int i=sn[x]-1;i>=0;i--){
   int c=st[x][i],j=0;
   while(C[c][j]!=x)j++;
   if(spatialBase(c,j,vfre[nv-1],p))return 1;
 }
 return 0;
}
static void verify_inverse(void){
 int bins[BINS];phaseR(bins);
 int count=choices(1,NULL),select=-1;
 for(int j=0;j<count;j++){
    int x=pool[j].x,y=pool[j].y,h=pool[j].h;
    Patch p;
    if(!find_tip(x,&p))continue;
    reset_();
    if(!plan_splitC(x,y,h)||nt>70)continue;
    if(!contactC(x,y,h,1,1))continue;
    assert(contactC(x,y,h,0,1));
    reset_();phaseR(bins);select=j;break;
 }
 fprintf(stderr,"plannable=%d selected=%d\n",count,select);
 assert(select>=0);
 int x=pool[select].x,h=pool[select].h;
 int added=0;int initial=sn[x];
 while(N4+6<=TG){
   Patch p;
   assert(find_tip(x,&p));
   assert(replaceS(p,1));nv--;added++;
 }
 assert(sn[x]==initial+3*added&&sn[x]>1024);
 reset_();phaseR(bins);
 counts orig=total;
 u64 pre[2],mid[2],post[2];digest(pre);
 int n=N4,n0=N0,order=sn[x],y=vfre[nv-1];
 assert(contactC(x,y,h,1,1));
 reset_();digest(mid);
 double ratio1=lastRatio;
 int cutsize=N4-n;
 assert(memcmp(pre,mid,16)&&N0==n0+1&&cutsize>=4);
 counts tmp=countpart(NULL,N4,1);assert(!memcmp(&total,&tmp,sizeof(counts)));
 phaseR(bins);
 assert(contactC(x,y,h,0,1));
 reset_();digest(post);phaseR(bins);
 tmp=countpart(NULL,N4,1);
 assert(n==N4&&n0==N0&&sn[x]==order&&vfre[nv-1]==y);
 assert(!memcmp(&tmp,&orig,sizeof(counts))&&!memcmp(&orig,&total,sizeof(counts))&&!memcmp(pre,post,16));
 fprintf(stderr,"initial order %d subdivisions %d high order %d N4 %d split +%d ratios %.14g %.14g product %.17g\n",initial,added,order,N4,cutsize,ratio1,lastRatio,ratio1*lastRatio);
 assert(fabs(ratio1*lastRatio-1.)<1.e-11);
}
