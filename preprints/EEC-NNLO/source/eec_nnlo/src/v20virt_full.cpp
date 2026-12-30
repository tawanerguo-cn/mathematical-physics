// SPDX-License-Identifier: GPL-3.0-or-later
#define V20VIRT_LIBRARY
#include "v20virt.cpp"
#ifdef _WIN32
#define EXP __declspec(dllexport)
#else
#define EXP
#endif
extern "C" EXP void full(int n,const double* input,double* output){
  for(int i=0;i<n;i++,input+=6,output+=6){
    R s{};
    for(int j=0;j<6;j++)s[j]=T(input[j]);
    auto v=sym(s);
    for(int j=0;j<6;j++)output[j]=double(v[j]);
  }
}
