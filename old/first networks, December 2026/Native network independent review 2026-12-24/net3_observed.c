// History of turned networks. See HISTORY_RULE.txt. Slices t=0..T-1 (periodic). Bond (a,p)->(b,q) with even permutation G, q=G[p].
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
static inline double U(){return (r64()>>11)*0x1p-53;}static inline int R(int n){return (int)(U()*n);}
#define NM 512
#define TM 32
static int n,T,L;static short nb[TM][NM][4],va[TM][NM][4];static unsigned char gg[TM][NM][4],pa[TM][NM][4];
static unsigned char P[12][4],PI[12][4],tri[24][3],cd[4][4][4],mul[12][12],inv[12];static int al[4][4][3];static int *mark,stamp=0;
static void tables(){int k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;int p[4]={a,b,c,d},v=0;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)v+=p[i]>p[j];if(v&1)continue;for(int i=0;i<4;i++){P[k][i]=p[i];PI[k][p[i]]=i;}k++;}
  for(int f=0;f<12;f++)for(int g=0;g<12;g++)for(int h=0;h<12;h++){int ok=1;for(int i=0;i<4;i++)ok&=P[h][i]==P[f][P[g][i]];if(ok)mul[f][g]=h;} // mul[f][g]=f after g
  for(int f=0;f<12;f++)for(int g=0;g<12;g++)if(mul[f][g]==0)inv[f]=g;
  int c[4][4]={{0}};for(int g=0;g<12;g++)for(int p=0;p<4;p++)al[p][P[g][p]][c[p][P[g][p]]++]=g;
  k=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int l=0;l<4;l++){if(a==b||a==l||b==l)continue;tri[k][0]=a;tri[k][1]=b;tri[k][2]=l;cd[a][b][l]=k++;}}
static inline int step(int t,int s){int code=s%24,c=s/24,in=tri[code][0],pv=tri[code][1],l=tri[code][2],r=6-in-pv-l;
  if(c<n){const unsigned char*G=P[gg[t][c][r]];return (n+nb[t][c][r])*24+cd[G[r]][G[in]][G[l]];}
  c-=n;int a=va[t][c][r],p=pa[t][c][r];const unsigned char*G=PI[gg[t][a][p]];return a*24+cd[p][G[in]][G[l]];}
static int through(int t,int*sd,int ns){stamp++;int c=0;for(int i=0;i<ns;i++){int s=sd[i];if(mark[s]==stamp)continue;c++;do{mark[s]=stamp;s=step(t,s);}while(mark[s]!=stamp);}return c;}
static int full(int t,long*h){stamp++;int c=0;for(int s0=0;s0<48*n;s0++){if(mark[s0]==stamp)continue;c++;int s=s0,len=0;do{mark[s]=stamp;s=step(t,s);len++;}while(s!=s0);h[len<31?len:31]+=len;}return c;}
static int seeds(int t,int*sd,int a,int p){int k=0,b=nb[t][a][p],q=P[gg[t][a][p]][p];for(int c=0;c<24;c++){if(tri[c][0]!=p&&tri[c][1]!=p&&tri[c][2]!=p)sd[k++]=a*24+c;if(tri[c][0]!=q&&tri[c][1]!=q&&tri[c][2]!=q)sd[k++]=(n+b)*24+c;}return k;}
static void setb(int t,int a,int p,int b,int g){nb[t][a][p]=b;gg[t][a][p]=g;int q=P[g][p];va[t][b][q]=a;pa[t][b][q]=p;}
static int distinct(int t,int a){for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(nb[t][a][i]==nb[t][a][j])return 0;return 1;}
// time map: A port (a,p) at t -> A port at u holding the same B port; h = turning picked up
static inline void phi(int t,int u,int a,int p,int*a2,int*p2,int*h){int b=nb[t][a][p],g=gg[t][a][p],q=P[g][p];*a2=va[u][b][q];*p2=pa[u][b][q];*h=mul[inv[gg[u][*a2][*p2]]][g];}
static int share(int t,int a,int a2){for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(nb[t][a][i]==nb[t][a2][j])return 1;return 0;}
static int shareB(int t,int b,int b2){for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(va[t][b][i]==va[t][b2][j])return 1;return 0;}
static int VB=0;
// time-loop count (x3) over the orbits of the given ports; -1 if some orbit is longer than a single swap
static int tl(int t,int u,int*S,int ns){int c=0;int done[32];int nd=0;for(int i=0;i<ns;i++){int s=S[i],sk=0;for(int k=0;k<nd;k++)if(done[k]==s)sk=1;if(sk)continue;int a,p,h,a2,p2,h2;phi(t,u,s/4,s%4,&a,&p,&h);done[nd++]=s;
    if(a*4+p==s){c+=(!VB||h==0)?3:1;continue;}
    phi(t,u,a,p,&a2,&p2,&h2);if(a2*4+p2!=s)return -1;done[nd++]=a*4+p;c+=(!VB||mul[h2][h]==0)?3:1;}return c;}
static int orb(int t,int u,int*S,int ns){int m=ns;for(int i=0;i<ns;i++){int a,p,h;phi(t,u,S[i]/4,S[i]%4,&a,&p,&h);int s=a*4+p,f=0;for(int k=0;k<m;k++)f|=S[k]==s;if(!f)S[m++]=s;}return m;}
static int okstep(int t,int u){for(int a=0;a<n;a++)for(int p=0;p<4;p++){int a2,p2,h;if(nb[t][a][p]==nb[u][a][p]&&gg[t][a][p]==gg[u][a][p])continue;phi(t,u,a,p,&a2,&p2,&h);if(a2*4+p2==a*4+p)continue;int a3,p3,h3;phi(t,u,a2,p2,&a3,&p3,&h3);if(a3*4+p3!=a*4+p)return 0;if(a2==a)return 0;
    int b=nb[t][a][p],b2=nb[t][a2][p2];if(!share(t,a,a2)&&!share(u,a,a2)&&!shareB(t,b,b2)&&!shareB(u,b,b2))return 0;}return 1;}
static void app(int t,int a,int p,int a2,int p2,int h){ // involution
  int b=nb[t][a][p],g=gg[t][a][p];if(a2<0){setb(t,a,p,b,mul[g][h]);return;}
  int b2=nb[t][a2][p2],g2=gg[t][a2][p2];setb(t,a,p,b2,mul[g2][h]);setb(t,a2,p2,b,mul[g][inv[h]]);}
static int pick(int t,int*a,int*p,int*a2,int*p2){
  if(U()<0.5){*a=R(n);*p=R(4);int s=R(4);if(s==*p)return 0;int b0=nb[t][*a][s],q0=P[gg[t][*a][s]][s],u=R(4);if(u==q0)return 0;*a2=va[t][b0][u];int w=pa[t][b0][u];*p2=R(4);if(*p2==w||*a2==*a)return 0;return 1;}
  int b=R(n),q=R(4),s=R(4);if(s==q)return 0;int a0=va[t][b][s],w0=pa[t][b][s],u=R(4);if(u==w0)return 0;int b2=nb[t][a0][u],w=P[gg[t][a0][u]][u],q2=R(4);if(q2==w||b2==b)return 0;
  *a=va[t][b][q];*p=pa[t][b][q];*a2=va[t][b2][q2];*p2=pa[t][b2][q2];return *a!=*a2;}
static int H[TM];static int D3;
static int timeall(){int S[4*NM],c=0;for(int t=0;t<T;t++){int u=(t+1)%T;static char m[4*NM];memset(m,0,4*n);for(int s=0;s<4*n;s++){if(m[s])continue;int o[8]={s};int k=orb(t,u,o,1);k=orb(t,u,o,k);int v=tl(t,u,o,1);if(v<0){puts("BAD orbit");exit(1);}c+=v;for(int i=0;i<k;i++)m[o[i]]=1;}}return c;}
static int inreg(int a){return a/L/L<L/2;}
static void report(long w,double acc){long h[32]={0};double c=0;double half[2]={0,0};for(int t=0;t<T;t++){int f=full(t,h);if(f!=H[t]){printf("BAD loops %d %d\n",f,H[t]);exit(1);}c+=f;if(!okstep(t,(t+1)%T)){puts("BAD step");exit(1);}}
  int d=timeall();if(d!=D3){printf("BAD time %d %d\n",d,D3);exit(1);}double tot=48.*n*T;
  double ch=0,tu=0;for(int t=0;t<T;t++)for(int s=0;s<4*n;s++){int a,p,hh;phi(t,(t+1)%T,s/4,s%4,&a,&p,&hh);if(a*4+p!=s)ch++;else if(hh)tu++;}
  printf("%6ld space loops/cell %.3f | six-loop share %.3f four %.3f | connections swapped per step %.3f turned %.3f | acc %.4f\n",w,c/2/(2.*n*T),h[6]/tot,h[4]/tot,ch/(4.*n*T),tu/(4.*n*T),acc);fflush(stdout);}
/* Included between report() and main() by instrument.py.
   Only observe the current state. Never call the generator or the loop routines. */
static FILE *frame_file;
static void snapshot(long w) {
    if (!frame_file) return;
    fprintf(frame_file,"{\"w\":%ld,\"L\":%d,\"T\":%d,\"rng\":[%llu,%llu],\"time3\":%d,\"cycles\":[",
      w,L,T,(unsigned long long)x[0],(unsigned long long)x[1],D3);
    for(int t=0;t<T;t++) fprintf(frame_file,"%s%d",t?",":"",H[t]);
    fprintf(frame_file,"],\"ports\":[");
    for(int t=0;t<T;t++) {
        fprintf(frame_file,"%s[",t?",":"");
        for(int a=0;a<n;a++)for(int p=0;p<4;p++){
            int b=nb[t][a][p],g=gg[t][a][p],q=P[g][p];
            if(va[t][b][q]!=a||pa[t][b][q]!=p){fprintf(stderr,"inconsistent reciprocal port\n");exit(3);}
            fprintf(frame_file,"%s%d",a||p?",":"",12*b+g);
        }
        fprintf(frame_file,"]");
    }
    fprintf(frame_file,"]}\n");
    if(fflush(frame_file) || ferror(frame_file)){fprintf(stderr,"snapshot failed\n");exit(3);}
}
static void observed_report(long w,double rate){
    report(w,rate);
    snapshot(w);
}
static void open_capture(int argc,char **argv) {
    if(argc<9 || atoi(argv[1])<2 || atoi(argv[1])>8 || atoi(argv[2])<2 ||
       atoi(argv[2])>TM || atol(argv[6])<8 || atol(argv[7])<0) {
        fprintf(stderr,"Expected L=2..8 T=2..32 space time variant sweeps>=8 prep>=0 seed [prepBits]\n");
        exit(2);
    }
    const char *name=getenv("NET3_FRAMES");
    if(!name || !*name) return;
    FILE *existing=fopen(name,"rb");
    if(existing){fclose(existing); fprintf(stderr,"refusing to overwrite frames\n");exit(2);}
    frame_file=fopen(name,"wbx");
    if(!frame_file){perror("create frames");exit(2);}
}

int main(int c,char**g){open_capture(c,g);tables();L=atoi(g[1]);T=atoi(g[2]);double bs=atof(g[3])*log(2)/2,bt=atof(g[4])*log(2)/3;VB=atoi(g[5]);long sw=atol(g[6]),prep=atol(g[7]);int seed=atoi(g[8]);n=L*L*L;x[1]^=(uint64_t)seed*2654435761u;for(int i=0;i<99;i++)r64();mark=calloc(48*n,sizeof(int));
  double pb=c>9?atof(g[9])*log(2)/2:0.3*log(2)/2;
  for(int t=0;t<T;t++)for(int j=0;j<4;j++)for(int a=0;a<n;a++){int X=a%L,Y=a/L%L,Z=a/L/L;if(j==1)X=(X+1)%L;if(j==2)Y=(Y+1)%L;if(j==3)Z=(Z+1)%L;setb(t,a,j,X+L*(Y+L*Z),0);}
  long hh[32]={0};for(int t=0;t<T;t++)H[t]=full(t,hh);D3=timeall();long acc=0,tot=0;if(!prep)observed_report(0,0);
  for(long w=1;w<=prep+sw;w++){int pr=w<=prep;double be=pr?pb:bs;for(long k=0;k<8L*n*(T>4?T/2:T);k++){tot++;
      int t0=R(T),W=U()<0.5?1:1+R(T),a,p,a2=-1,p2=-1,h;if(pr&&U()<0.6)W=T;int fu=W==T;
      if(U()<0.3){a=R(n);p=R(4);h=al[p][p][R(3)];if(h==0)continue;}else{if(!pick(t0,&a,&p,&a2,&p2))continue;h=al[p][p2][R(3)];}
      if(pr&&(!inreg(a)||(a2>=0&&!inreg(a2))))continue;
      int z=(t0+T-1)%T,e=(t0+W-1)%T,u=(t0+W)%T,S1[24],S2[24],n1=0,n2=0,d3=0;
      if(!fu){S1[0]=S2[0]=a*4+p;n1=n2=1;if(a2>=0){S1[1]=S2[1]=a2*4+p2;n1=n2=2;}n1=orb(z,t0,S1,n1);n2=orb(e,u,S2,n2);int v1=tl(z,t0,S1,n1),v2=tl(e,u,S2,n2);d3=-v1-v2;
        for(int i=0;i<W;i++)app((t0+i)%T,a,p,a2,p2,h);int v3=tl(z,t0,S1,n1),v4=v3<0?-1:tl(e,u,S2,n2);for(int i=0;i<W;i++)app((t0+i)%T,a,p,a2,p2,a2<0?inv[h]:h);
        if(v3<0||v4<0)continue;d3+=v3+v4;}
      double E=bt*d3;double lu=log(U()+1e-300);int dh[TM],i=0,ok=1; // space loops slice by slice
      for(;i<W;i++){int t=(t0+i)%T,sd[64],ns=seeds(t,sd,a,p);if(a2>=0)ns+=seeds(t,sd+ns,a2,p2);int c0=through(t,sd,ns);app(t,a,p,a2,p2,h);if(a2>=0&&!(distinct(t,a)&&distinct(t,a2))){ok=0;i++;break;}dh[i]=through(t,sd,ns)-c0;E+=be*dh[i];if(E+be*24*(W-1-i)<lu){ok=0;i++;break;}}
      if(ok&&E<lu)ok=0;
      if(ok&&T>1)for(int s=-1;s<W&&ok;s++)if(!okstep((t0+s+T)%T,(t0+s+1)%T))ok=0;
      if(ok){acc++;D3+=d3;for(int s=0;s<W;s++)H[(t0+s)%T]+=dh[s];}
      else for(int s=0;s<i;s++)app((t0+s)%T,a,p,a2,p2,a2<0?inv[h]:h);}
    if(w==prep){printf("-- half scrambled --\n");observed_report(w,(double)acc/tot);acc=tot=0;}
    else if(!pr&&(w-prep)%(sw/8)==0)observed_report(w,(double)acc/tot);}
  return 0;}
