// SPDX-License-Identifier: GPL-3.0-or-later
// Fff calibration channel of v20virt_faf.cpp, without the other five colours.
#include <cmath>
#include <array>
using T=long double;
inline T sq(T x){return x*x;}
#include "kernels.hpp"
constexpr int pairs[6][4]={{0,1,2,3},{2,3,0,1},{0,2,1,3},{1,3,0,2},{0,3,1,2},{1,2,0,3}};
constexpr int idx[4][4]={{-1,0,1,2},{0,-1,3,4},{1,3,-1,5},{2,4,5,-1}};
#ifdef _WIN32
#define PUBLIC __declspec(dllexport)
#else
#define PUBLIC
#endif
extern "C" PUBLIC void ff(int n,const double *s,double*out){
    for(int h=0;h<n;++h,s+=6){
        T value=0;
        for(const auto &o:pairs){
            int i=o[0],j=o[1],k=o[2],m=o[3];
            T a=s[idx[i][j]],b=s[idx[i][k]],c=s[idx[i][m]],d=s[idx[j][k]],e=s[idx[j][m]],f=s[idx[k][m]];
            T row[4]={};
            tree3(a,b,c,d,e,f,b*e-c*d,row);
            value+=row[0]*(T(4)*logl(f)/3-T(20)/9);
        }
        out[h]=double(value);
    }
}
