// Fixed-size sorting network, preserving the original 15-bit encoding.
static inline void order2(int *x,int*y){int a=*x,b=*y;*x=a<b?a:b;*y=a<b?b:a;}
static inline u64 key(const int*v,int n){
 int a=v[0];
 if(n==1)return a+1;
 int b=v[1];order2(&a,&b);
 u64 ab=((u64)(a+1)<<15)|(b+1);
 if(n==2)return ab;
 int c=v[2];
 if(n==3){
   order2(&b,&c);order2(&a,&b);
   return ((u64)(a+1)<<30)|((u64)(b+1)<<15)|(c+1);
 }
 int d=v[3];order2(&c,&d);order2(&a,&c);order2(&b,&d);order2(&b,&c);
 return ((u64)(a+1)<<45)|((u64)(b+1)<<30)|((u64)(c+1)<<15)|(d+1);
}
