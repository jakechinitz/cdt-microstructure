/* Deterministic enumeration only. Keep the sampler out of this calculation. */
#define main old_main
#include "../Native network toy 2026-12-23/net3.c"
#undef main
#include <assert.h>
static int sc(void) {
    long hist[32]={0};
    int c=full(1,hist);
    assert(c%2==0 && okstep(0,1) && okstep(1,0));
    for(int a=0;a<n;a++)assert(distinct(1,a));
    return c/2;
}
int main(void) {
    tables(); L=4; T=12; n=L*L*L; VB=1;
    mark=calloc(48*n,sizeof(int));assert(mark);
    for(int t=0;t<T;t++)for(int a=0;a<n;a++)for(int p=0;p<4;p++){
        int i=a%L,j=(a/L)%L,k=a/L/L;
        if(p==1)i=(i+1)%L;
        if(p==2)j=(j+1)%L;
        if(p==3)k=(k+1)%L;
        setb(t,a,p,i+L*(j+L*k),0);
    }
    int F=sc(),D=timeall(),hist[25]={0},cnt=0;
    assert(F==256 && D==3*256*T);
    for(int s=0;s<4;s++)for(int u=0;u<4;u++)if(s!=u){
        int m=va[1][nb[1][0][s]][u];
        for(int p=0;p<4;p++)if(p!=s)for(int q=0;q<4;q++)if(q!=u)for(int j=0;j<3;j++){
            int h=al[p][q][j];
            app(1,0,p,m,q,h);
            int loss=F-sc();
            assert(loss>=0 && loss<=24);
            assert(D-timeall()==6);
            hist[loss]++;cnt++;
            app(1,0,p,m,q,h);
            assert(sc()==F && timeall()==D);
        }
    }
    assert(cnt==324);
    printf("A0: %d oriented local proposals with frame choices. Both boundaries together cost two nominal time bits.\n",cnt);
    for(int i=0;i<25;i++)if(hist[i])printf("Lost spatial loops %d in %d proposals\n",i,hist[i]);
    for(int p=0;p<4;p++)for(int j=0;j<3;j++){
        int h=al[p][p][j];if(h==0)continue;
        app(1,0,p,-1,-1,h);
        assert(F-sc()==4 && D-timeall()==4);
        app(1,0,p,-1,-1,inv[h]);
    }
    printf("8 single turns tested. Each loses 4 spatial loops and 4/3 time units across both boundaries.\n");
    int h=al[0][0][1];assert(h!=0);
    for(int kind=0;kind<2;kind++){
        int base=F*T;
        for(int duration=1;duration<=2;duration++){
            if(!kind)app(duration,0,2,1,2,0);
            else app(duration,0,0,-1,-1,h);
            int total=0;
            for(int t=0;t<T;t++){
                long hist2[32]={0};
                total+=full(t,hist2)/2;
                assert(okstep(t,(t+1)%T));
            }
            int loss=base-total, t3=D-timeall();
            assert(loss==duration*(kind?4:6) && t3==(kind?4:6));
            printf("%s duration %d: spatial loop loss %d, time loss %d/3\n",kind?"turn":"swap",duration,loss,t3);
        }
        for(int t=1;t<=2;t++){
            if(!kind)app(t,0,2,1,2,0);
            else app(t,0,0,-1,-1,inv[h]);
        }
        assert(sc()==F && timeall()==D);
    }
    return 0;
}
