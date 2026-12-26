#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
static uint64_t x[2]={88172645463325252ULL,1234567};static inline uint64_t r64(){uint64_t a=x[0],b=x[1];x[0]=b;a^=a<<23;x[1]=a^b^(a>>17)^(b>>26);return x[1]+b;}
int main(int c,char**g){int L=atoi(g[1]);long T=atol(g[2]);int mode=atoi(g[3]);x[1]^=(uint64_t)atoi(g[4])*2654435761u;for(int i=0;i<99;i++)r64();
 int n=L*L*L,N=2*n;int*nb=malloc(sizeof(int)*4*N);for(int a=0;a<n;a++)for(int j=0;j<4;j++){int X=a%L,Y=a/L%L,Z=a/L/L;if(j==1)X=(X+1)%L;if(j==2)Y=(Y+1)%L;if(j==3)Z=(Z+1)%L;int b=n+X+L*(Y+L*Z);nb[4*a+j]=b;nb[4*b+j]=a;}
 int*h=calloc(N,4);double m0=0,m1=0;for(long t=0;t<T;t++){for(int k=0;k<N;k++){int i=(int)(((unsigned __int128)r64()*N)>>64);int m=h[i];for(int j=0;j<4;j++){int y=nb[4*i+j];if(h[y]>m)m=h[y];
   if(mode==1)for(int l=0;l<4;l++){int z=nb[4*y+l];if(h[z]>m)m=h[z];}}h[i]=m+1;}
  if(t+1==T/2){for(int i=0;i<N;i++)m0+=h[i];}}
 for(int i=0;i<N;i++)m1+=h[i];double v=(m1-m0)/N/(T-T/2);printf("L=%d cells=%d order=%s speed %.4f steps per cell-firing -> events per cell per tick %.4f\n",L,N,mode?"share a cell":"share a bond",v,1/v);}
