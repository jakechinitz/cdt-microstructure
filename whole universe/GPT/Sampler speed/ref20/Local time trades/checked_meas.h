
static int VI[MV],VL[MV];static double ph[MV];
static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?-1:x>y;}
static void prof(long sw){ // smooth time and size of space along it
 int n=0,mx=0;for(int v=0;v<MV;v++)if(sn[v]){VI[v]=n;VL[n++]=v;if(sn[v]>mx)mx=sn[v];}
 static int eu[400000],ev_[400000],ew[400000];int m=0;long bad=0;for(u64 i=0;i<=M;i++)if(T[i].k){if(T[i].k<(1ull<<30)){eu[m]=VI[(int)(T[i].k>>15)-1];ev_[m]=VI[(int)(T[i].k&32767)-1];ew[m++]=T[i].w;}}
 for(int i=0;i<N4;i++){int*q=C[alive[i]];for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)for(int c=b+1;c<5;c++)bad+=WW(q[a],q[b])+WW(q[b],q[c])!=WW(q[a],q[c]);}
 // minimise sum (ph_v - ph_u - w... ) by conjugate gradients: ph lives on the cover, ph_v = ph_u + step, one turn = 1
 static double x[MV],r[MV],pp[MV],Ap[MV];for(int i=0;i<n;i++)x[i]=r[i]=0;for(int e=0;e<m;e++){r[eu[e]]+=ew[e];r[ev_[e]]-=ew[e];} // want x_v - x_u + w = small
 double rr=0;for(int i=0;i<n;i++){pp[i]=r[i];rr+=r[i]*r[i];}for(int it=0;it<4000&&rr>1e-20;it++){for(int i=0;i<n;i++)Ap[i]=0;for(int e=0;e<m;e++){double z=pp[eu[e]]-pp[ev_[e]];Ap[eu[e]]+=z;Ap[ev_[e]]-=z;}double q=0;for(int i=0;i<n;i++)q+=pp[i]*Ap[i];double al=rr/q,rn=0;for(int i=0;i<n;i++){x[i]+=al*pp[i];r[i]-=al*Ap[i];rn+=r[i]*r[i];}double be=rn/rr;rr=rn;for(int i=0;i<n;i++)pp[i]=r[i]+be*pp[i];}
 static double tc[MC];for(int i=0;i<N4;i++){int*q=C[alive[i]];double z=0;for(int a=0;a<5;a++)z+=(x[VI[q[a]]]+WW(q[0],q[a]))/5;tc[i]=z-floor(z);}
 // even out: V ~ sqrt(dN/dphi), step of proper time ~ sqrt(dN/dphi) dphi
 const int B=400;static double den[400],sm[400];for(int i=0;i<B;i++)den[i]=0;for(int i=0;i<N4;i++)den[(int)(tc[i]*B)%B]++;double best=0;
 // smooth over windows holding about 2 percent of pieces
 for(int i=0;i<B;i++){double s=den[i];int k=0;while(s<N4*.02&&k<B/2-1){k++;s+=den[(i+k)%B]+den[(i-k+B)%B];}sm[i]=s/(2*k+1)*B;}
 double L=0;for(int i=0;i<B;i++)L+=sqrt(sm[i])/B;double out[20]={0},w20[20]={0};int im=0;for(int i=0;i<B;i++)if(sm[i]>sm[im])im=i;double tau=0;for(int j=0;j<B;j++){int i=(im+B/2+j)%B;double dt=sqrt(sm[i])/B/L;int b=(int)(tau*20);if(b>19)b=19;out[b]+=sqrt(sm[i])*dt;w20[b]+=dt;tau+=dt;}
 // V in cells of space: total pieces = c * sum V dtau ; show V relative to its mean
 double hi=0,lo=1e99,mean=0;for(int b=0;b<20;b++){out[b]=w20[b]?out[b]/w20[b]:0;mean+=out[b]/20;}for(int b=0;b<20;b++){out[b]/=mean;if(out[b]>hi)hi=out[b];if(out[b]<lo)lo=out[b];}int half=0;for(int b=0;b<20;b++)half+=out[b]>(hi+lo)/2;
 // shortest way round
 static int D[MV*3],Q[MV*3];int g=999;for(int t=0;t<40;t++){int s=RI(n);for(int i=0;i<3*n;i++)D[i]=-1;static int*ad[MV];static int hd[MV+1],nb_[800000],nw_[800000];if(!t){for(int i=0;i<=n;i++)hd[i]=0;for(int e=0;e<m;e++){hd[eu[e]+1]++;hd[ev_[e]+1]++;}for(int i=0;i<n;i++)hd[i+1]+=hd[i];static int f[MV];memcpy(f,hd,4*n);for(int e=0;e<m;e++){nb_[f[eu[e]]]=ev_[e];nw_[f[eu[e]]++]=ew[e];nb_[f[ev_[e]]]=eu[e];nw_[f[ev_[e]]++]=-ew[e];}}int h=0,q=0;D[n+s]=0;Q[q++]=n+s;while(h<q){int c=Q[h++],l=c/n,u=c%n;for(int j=hd[u];j<hd[u+1];j++){int l2=l+nw_[j];if(l2<0||l2>2)continue;int y=l2*n+nb_[j];if(D[y]<0){D[y]=D[c]+1;Q[q++]=y;}}}if(D[2*n+s]>=0&&D[2*n+s]<g)g=D[2*n+s];}
 if(FIX){if(!wit_ok())exit(94);g=FIX;}printf("sweep %ld N4 %d N0 %d busiest %.3f | round trip %d | bad loops %ld | V max/min %.1f, hump covers %.2f of time | V:",sw,N4,N0,(double)mx/N4,g,bad,hi/lo,half/20.);for(int b=0;b<20;b++)printf(" %.2f",out[b]);printf("\n");fflush(stdout);}
