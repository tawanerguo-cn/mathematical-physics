// SPDX-License-Identifier: GPL-3.0-or-later
// Sparse evaluation of v20virt_blocks. Table is loaded at runtime.
// Fortran scalar functions use one setup for all 410 labels.
#include <cstdint>
#include <cmath>
#include <memory>
#include <algorithm>
#include <vector>
#include <array>
#ifdef QUAD
#include <quadmath.h>
using T=__float128;
#else
using T=long double;
#endif
#if defined(QUAD) || defined(MIX)
using F=__float128;
#else
using F=long double;
#endif
#ifdef _WIN32
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
extern "C" void vrestform_(F*,F*,F*);
struct mulpair{uint16_t i,j;};
struct Piece{int coef,end;};
struct Cell{int form,col,end;};
struct Rule{
 std::vector<mulpair> seq;
 std::vector<Piece> coeff;
 std::vector<Cell> forms;
 std::vector<uint16_t> ix;
};
static Rule db;
extern "C" EXP void vrestinit(int n,mulpair*seq,int m,Piece*coef,int j,Cell*c,int k,uint16_t*i){
 db.seq.assign(seq,seq+n);db.coeff.assign(coef,coef+m);
 db.forms.assign(c,c+j);db.ix.assign(i,i+k);
}
inline void one(const double* s,double* y,T* mon){
 F a[6],b[11],fun[410];
 for(int i=0;i<6;i++)b[i]=a[i]=F(s[i]);
 b[6]=a[0]+a[1]+a[3];b[7]=a[0]+a[2]+a[4];
 b[8]=a[1]+a[2]+a[5];b[9]=a[3]+a[4]+a[5];
 b[10]=b[6]+b[9]-a[3]+a[2];
 vrestform_(a,b,fun);
 int z=0;
 mon[z++]=T(1);
 for(int j=0;j<10;j++){
    T t=T(b[j]);mon[z++]=t;mon[z++]=T(1)/t;
 }
 for(auto a:db.seq){mon[z]=mon[a.i]*mon[a.j];++z;}
 int k=0,j=0;
 T acc[6]={};
 const uint16_t *iv=db.ix.data();
 for(auto c:db.forms){
   T sum=T(0);
   for(;j<c.end;++j){
     auto d=db.coeff[j];
     T p=T(0);
     while(k<d.end)p+=mon[iv[k++]];
     sum+=p*T(d.coef);
   }
   acc[c.col]+=sum*T(fun[c.form]);
 }
 const T scale=T(1)/T(9216);
 y[0]=double(4*acc[0]*scale);y[1]=double((2*acc[1]-4*acc[0])*scale);
 y[2]=double((acc[2]-acc[1]+acc[0])*scale);
 y[3]=double(2*acc[3]*scale);y[4]=double((acc[4]-acc[3])*scale);
 y[5]=double(acc[5]*scale);
}
extern "C" EXP void vrestcall(int n,const double* input,double* output){
 auto m=std::make_unique<T[]>(21+db.seq.size());
 for(int i=0;i<n;i++)one(input+6*i,output+6*i,m.get());
}
