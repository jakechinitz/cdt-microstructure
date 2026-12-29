// Isolate a reversible time-arrow proposal, then enlarge only its central star.
static u64 baseline[2];
static int reversible_block(int x,int u,int h,int c,int *changed){
 u64 orig[2],mid[2],post[2];counts prev=total;memcpy(orig,baseline,16);
 reset_();
 if(!block(x,u,h,c)){reset_();return 0;}
 *changed=LA;
 reset_();digest(mid);
 assert(memcmp(orig,mid,16));
 counts tmp=countpart(NULL,N4,1);assert(!memcmp(&tmp,&total,sizeof(counts)));
 assert(block(x,u,h,c));reset_();digest(post);
 assert(!memcmp(&total,&prev,sizeof(counts))&&!memcmp(orig,post,16));
 return 1;
}
static void verify_block(void){
 int bins[BINS];phaseR(bins);digest(baseline);
 int x=-1,u=-1,h=0,changed=0;
 for(int j=0;j<N4&&x<0;j++){
    int c=alive[j];
    for(int a=0;a<5&&x<0;a++){
       int v=C[c][a];Patch p;
       if(sn[v]>100||!find_tip(v,&p))continue;
       for(int z=0;z<5&&x<0;z++)if(z!=a&&C[c][z]!=p.m){
          int side=C[c][z];
          // Use a spoke that will remain on the outer boundary.
          int in=0;for(int b=0;b<4;b++)in+=p.f[b]==side;
          if(in)continue;
          for(int l=-1;l<=1;l+=2){
             if(!reversible_block(v,side,l,c,&changed))continue;
             x=v;u=side;h=l;break;
          }
       }
    }
 }
 fprintf(stderr,"selected %d %d %d previous class %d\n",x,u,h,changed);assert(x>=0);
 phaseR(bins);
 int initial=sn[x],added=0;
 while(N4+6<=TG){
   Patch p;assert(find_tip(x,&p));assert(replaceS(p,1));nv--;added++;
 }
 assert(sn[x]==initial+3*added&&sn[x]>1024);
 reset_();phaseR(bins);
 digest(baseline);int pick=-1;
 for(int i=0;i<sn[x];i++)if(has(st[x][i],u)){pick=st[x][i];break;}
 assert(pick>=0);
 assert(reversible_block(x,u,h,pick,&changed));
 phaseR(bins);
 fprintf(stderr,"class=%d order=%d volume=%d block reversed\n",changed,sn[x],N4);
}
