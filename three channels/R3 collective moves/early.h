// On audited simplicial complexes the neighbours opposite the vertices outside
// an n-face are precisely the immediate neighbours in the link's dual.
static bool near(T&t,int a,int b){
 for(int i:t.pn[a])if(i==b)return true;return false;
}
static bool possible(T&t,const T::Site&s){
 if(!s.pre_ok)return false;
 if(s.mt!=Move::M42&&s.mt!=Move::M64&&s.mt!=Move::M33&&s.mt!=Move::M46)return true;
 int n=0,q[3];
 for(int i=0;i<5;i++){
    int v=t.pv[s.P][i];
    if(v!=s.v[0]&&v!=s.v[1]&&(s.n==2||v!=s.v[2]))q[n++]=t.pn[s.P][i];
 }
 bool ab=near(t,q[0],q[1]);
 if(s.mt==Move::M33)return ab;
 if(s.mt==Move::M42)return ab&&near(t,q[1],q[2])&&near(t,q[0],q[2]);
 if(s.mt==Move::M64)return ab||near(t,q[1],q[2])||near(t,q[0],q[2]);
 for(int k:t.pn[q[0]])if(k!=s.P&&near(t,q[1],k))return true;
 return false;
}
