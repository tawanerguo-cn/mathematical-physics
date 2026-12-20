// Repeat the full 120-label contraction in binary128; only the input invariants
// and the output of the complete sum are long double.
extern "C" void project(const long double *s,const int *ex,int n,const int *ptr,const int *index,
   const long long *num,const int *den,const int *tag,int m,long double *out){
 using Q=__float128;
 Q res[5]={};
 for(int p=0;p<120;p++){
   Q b[32]={1},a[10][6],v[1024];
   int k=0;
   for(int i=0;i<5;i++)for(int j=i+1;j<5;j++,k++){
     Q t=s[10*p+k];a[k][0]=1;
     for(int l=1;l<=5;l++)a[k][l]=t*a[k][l-1];
     for(int u=0;u<32;u++)if((u>>i)&(u>>j)&1)b[u]+=t;
   }
   for(int j=0;j<n;j++){
     Q x=1;
     for(int i=0;i<10;i++)x*=a[i][ex[i*n+j]];
     v[j]=x;
   }
   for(int i=0;i<m;i++){
     Q z=0,d=1;
     for(int j=ptr[i];j<ptr[i+1];j++)z+=v[index[j]]*num[j];
     for(int j=0;j<6;j++)d*=b[den[6*i+j]];
     res[tag[i]]+=z/d;
   }
 }
 for(int i=0;i<5;i++)out[i]=res[i];
}
