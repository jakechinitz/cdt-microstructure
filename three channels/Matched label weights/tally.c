__declspec(dllexport) void tally(int n, int (*a)[4],int *t, long long *out){
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
out[t[x0]*39+0]++;
}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3<=x0||x3<=x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
out[t[x0]*39+1]++;
}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4<=x0||x4<=x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+2]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3<=x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3))continue;
out[t[x0]*39+3]++;
}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4<=x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5<=x0||x5<=x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+4]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3<=x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4==x0||x4<=x1||x4==x2||x4<=x3||(a[x2][0]!=x4&&a[x2][1]!=x4&&a[x2][2]!=x4&&a[x2][3]!=x4))continue;
out[t[x0]*39+5]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4<=x0||x4==x1||x4==x2||x4<=x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+6]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+7]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3<=x0||x3<=x1||x3<=x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3)||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
out[t[x0]*39+8]++;
}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4<=x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x0][i6]; if(x6<=x0||x6<=x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+9]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x1][i5]; if(x5==x0||x5==x1||x5==x2||x5<=x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+10]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x2][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x3][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+11]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x2][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+12]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5<=x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+13]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x3][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5<=x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+14]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4<=x0||x4==x1||x4==x2||x4<=x3||(a[x2][0]!=x4&&a[x2][1]!=x4&&a[x2][2]!=x4&&a[x2][3]!=x4))continue;
out[t[x0]*39+15]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+16]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4<=x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+17]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2<=x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4<=x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x5][i6]; if(x6<=x0||x6==x1||x6==x2||x6==x3||x6==x4||x6==x5)continue;
for(int i7=0;i7<4;i7++){int x7=a[x0][i7]; if(x7<=x0||x7<=x1||x7==x2||x7==x3||x7==x4||x7==x5||x7==x6||(a[x6][0]!=x7&&a[x6][1]!=x7&&a[x6][2]!=x7&&a[x6][3]!=x7))continue;
out[t[x0]*39+18]++;
}}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x3][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6<=x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+19]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4<=x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x3][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+20]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2==x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3<=x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x2][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x2][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6<=x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+21]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x4][i6]; if(x6<=x0||x6==x1||x6==x2||x6==x3||x6==x4||x6<=x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+22]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x2][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+23]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x3][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+24]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x1][i2]; if(x2==x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x3][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x0][i6]; if(x6==x0||x6<=x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+25]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x4][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4)continue;
for(int i6=0;i6<4;i6++){int x6=a[x1][i6]; if(x6==x0||x6==x1||x6==x2||x6==x3||x6==x4||x6==x5||(a[x5][0]!=x6&&a[x5][1]!=x6&&a[x5][2]!=x6&&a[x5][3]!=x6))continue;
out[t[x0]*39+26]++;
}}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4<=x0||x4==x1||x4==x2||x4<=x3||(a[x2][0]!=x4&&a[x2][1]!=x4&&a[x2][2]!=x4&&a[x2][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x1][i5]; if(x5<=x0||x5==x1||x5==x2||x5<=x3||x5<=x4||(a[x2][0]!=x5&&a[x2][1]!=x5&&a[x2][2]!=x5&&a[x2][3]!=x5))continue;
out[t[x0]*39+27]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3==x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x2][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x2][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5<=x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+28]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3==x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x2][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+29]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x2][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x3][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+30]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1)continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4<=x3||(a[x2][0]!=x4&&a[x2][1]!=x4&&a[x2][2]!=x4&&a[x2][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x3][i5]; if(x5<=x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+31]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x2][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x3][0]!=x5&&a[x3][1]!=x5&&a[x3][2]!=x5&&a[x3][3]!=x5))continue;
out[t[x0]*39+32]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x3][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+33]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3==x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5<=x4||(a[x3][0]!=x5&&a[x3][1]!=x5&&a[x3][2]!=x5&&a[x3][3]!=x5))continue;
out[t[x0]*39+34]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1<=x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3==x0||x3==x1||x3<=x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3)continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x4][0]!=x5&&a[x4][1]!=x5&&a[x4][2]!=x5&&a[x4][3]!=x5))continue;
out[t[x0]*39+35]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2)continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
for(int i5=0;i5<4;i5++){int x5=a[x0][i5]; if(x5==x0||x5==x1||x5==x2||x5==x3||x5==x4||(a[x3][0]!=x5&&a[x3][1]!=x5&&a[x3][2]!=x5&&a[x3][3]!=x5))continue;
out[t[x0]*39+36]++;
}}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2==x0||x2<=x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x0][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x1][0]!=x3&&a[x1][1]!=x3&&a[x1][2]!=x3&&a[x1][3]!=x3)||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x1][i4]; if(x4==x0||x4==x1||x4==x2||x4==x3||(a[x2][0]!=x4&&a[x2][1]!=x4&&a[x2][2]!=x4&&a[x2][3]!=x4))continue;
out[t[x0]*39+37]++;
}}}}}
for(int x0=0;x0<n;x0++){
for(int i1=0;i1<4;i1++){int x1=a[x0][i1]; if(x1==x0)continue;
for(int i2=0;i2<4;i2++){int x2=a[x0][i2]; if(x2<=x0||x2==x1||(a[x1][0]!=x2&&a[x1][1]!=x2&&a[x1][2]!=x2&&a[x1][3]!=x2))continue;
for(int i3=0;i3<4;i3++){int x3=a[x1][i3]; if(x3<=x0||x3==x1||x3==x2||(a[x2][0]!=x3&&a[x2][1]!=x3&&a[x2][2]!=x3&&a[x2][3]!=x3))continue;
for(int i4=0;i4<4;i4++){int x4=a[x0][i4]; if(x4<=x0||x4==x1||x4<=x2||x4==x3||(a[x1][0]!=x4&&a[x1][1]!=x4&&a[x1][2]!=x4&&a[x1][3]!=x4)||(a[x3][0]!=x4&&a[x3][1]!=x4&&a[x3][2]!=x4&&a[x3][3]!=x4))continue;
out[t[x0]*39+38]++;
}}}}}
}