/* Direct static tests. Original engine entry point is never run. */
#define main original_entry
#ifdef SWAP_ONLY
#include "../Native network toy 2026-12-23/net4s.c"
#else
#include "../Native network toy 2026-12-23/net4.c"
#endif
#undef main
#include <assert.h>
int main(void) {
    L=4; n=64; T=24; VB=1; tables();
    mark=calloc(48*n,sizeof(int));assert(mark);
    for(int t=0;t<T;t++)for(int a=0;a<n;a++)for(int p=0;p<4;p++){
        int x=a%4,y=a/4%4,z=a/16;
        if(p==1)x=(x+1)%4;
        if(p==2)y=(y+1)%4;
        if(p==3)z=(z+1)%4;
        setb(t,a,p,x+4*y+16*z,0);
    }
    int base=timeall(); assert(base==3*256*T);
    for(KD=3;KD<=12;KD++){
        for(int h=0;h<12;h++){
            if(P[h][2]!=3)continue;
            assert(share(0,0,1));
            for(int t=0;t<KD;t++)app(t,0,2,1,3,h);
            assert(life(0,2)&&life(1,3));
            for(int t=0;t<T;t++){
                assert(okstep(t,(t+1)%T));
                for(int a=0;a<n;a++)assert(distinct(t,a));
                long hist[32]={0};
                assert(full(t,hist)==(t<KD?500:512));
            }
            assert(timeall()==base-6);
            if(KD==3){
                int hist[3073]={0};stamp++;
                for(int s=0;s<48*n;s++)if(mark[s]!=stamp){
                    int k=s,len=0;
                    do{mark[k]=stamp;len++;k=step(0,k);}while(k!=s);
                    hist[len]++;
                }
                printf("h %d G %d%d%d%d E=250 time loss=2 spectrum",h,P[h][0],P[h][1],P[h][2],P[h][3]);
                for(int k=1;k<=3072;k++)if(hist[k])printf(" %d:%d",k,hist[k]/2);
                puts("");
            }
            for(int t=0;t<KD;t++)app(t,0,2,1,3,h);
            assert(timeall()==base);
        }
    }
    puts("PASS: both boundaries, KD=3 through 12, spatial counts, distinct, life, okstep");
    return 0;
}
