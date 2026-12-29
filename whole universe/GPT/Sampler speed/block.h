// The two nonempty sides in the opposite tetrahedron are the two
// equivalence classes to unite. If one is missing there are no unions.
 for(int i=0;i<n;i++){
   int c=st[v][i];const int *p=C[c];
   unsigned bit=1u<<where_in(p,v), b=parts(c);
   unsigned lo=b&31&~bit,hi=(b>>5)&~bit;
   for(int j=0;j<5;j++){
     int z=p[j];
     if(stamp[z]!=gen){stamp[z]=gen;parent[z]=z;}
   }
   if(!lo||!hi)continue;
   for(int side=0;side<2;side++){
     unsigned bits=side?hi:lo;
     if(!(bits&(bits-1)))continue;
     int y=p[__builtin_ctz(bits)];while(parent[y]!=y)y=parent[y];
     for(bits&=bits-1;bits;bits&=bits-1){
       int z=p[__builtin_ctz(bits)];while(parent[z]!=z)z=parent[z];
       parent[z]=y;
     }
   }
 }
