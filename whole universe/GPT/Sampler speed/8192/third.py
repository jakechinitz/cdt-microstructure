from pipeline import alter as first
def alter(s,p,version):
 s=first(s,p,version)
 if p.name!='longk.c':return s
 i=s.index(' if(++gen==2000000000)')
 j=s.index('  unsigned old=parts(c)',i)
 s=s[:i]+''' // Visit only the equivalence class containing u. Every nonzero
 // pair of sides in the opposite tetrahedron generates its two cliques.
 static int when[MC],list[1024];
 static unsigned mask[MC];
 if(++gen==2000000000){memset(stamp,0,sizeof stamp);memset(when,0,sizeof when);gen=1;}
 int total_cells=0;
 stamp[u]=gen;setp(v,u,b);
 for(int t=0;t<np;t++){
    int z=pe[t][1],sm=sn[z]<sn[v]?z:v,other=sm==v?z:v;
    if(t&&raw(v,z)!=a)return 0;
    for(int i=0;i<sn[sm];i++){
      int c=st[sm][i];if(!local_has(c,other))continue;
      int *p=C[c];unsigned vx=1u<<where_in(p,v),ux=1u<<where_in(p,z);
      if(when[c]!=gen){when[c]=gen;list[total_cells++]=c;mask[c]=0;}
      mask[c]|=ux;
      unsigned P=parts(c),lo=P&31,hi=P>>5;
      unsigned L=lo&~vx,H=hi&~vx;
      if(!L||!H){if(!a&&!((sign==1?lo:hi)&vx))return 0;continue;}
      if(!a&&!((sign==1?H:L)&ux))return 0;
      unsigned side=L&ux?L:H&ux?H:0;
      for(unsigned q=side&~ux;q;q&=q-1){
         int y=p[__builtin_ctz(q)];if(stamp[y]!=gen){stamp[y]=gen;setp(v,y,b);}
      }
    }
 }
 D=sizeB=0;
 for(int i=0;i<total_cells;i++){
  int c=list[i],*p=C[c];unsigned used=mask[c];
'''+s[j:]
 return s
