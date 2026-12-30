"""Reuse the v5 archive and generated scalar kernels. No edits to v5 files."""
from pathlib import Path
import subprocess
import re
import sympy as S

ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'src'
BUILD=ROOT/'build/v6rv'
OLD=ROOT/'build/v5d4'

def write_base():
    BUILD.mkdir(parents=True,exist_ok=True)
    v=(SRC/'v5d4.cpp').read_text()
    props=v[:v.index('Row Ar(')]
    a=v[v.index('Row Ar('):v.index('V solveA(')]
    b=v[v.index('V Br('):v.index('V solveB(')]
    (BUILD/'rv.inc').write_text(props+a+b)
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-DEXTENDED','-I'+str(SRC),'-I'+str(OLD),'-I'+str(BUILD),str(SRC/'v6rv.cpp'),'-o',str(BUILD/'quad')],check=True)
    return props,b

def probes(props,b):
    # Independent binary128 replay of the unexpanded B kernel on the 12 rays.
    geo=(SRC/'v4b_geom.hpp').read_text()
    geo=geo[geo.index('inline T sq('):geo.index('std::vector<Point> grid(')]
    lib=(SRC/'v5d4.hpp').read_text().split('#include "v4b_geom.hpp"')[1]
    for name in ('tree.inc','uc12.inc'):
        lib=lib.replace('#include "'+name+'"',(OLD/name).read_text())
    h='0'
    for j in range(20,0,-1):
        k=S.bernoulli(2*j)/S.factorial(2*j+1)
        h='('+str(S.N(k,44))+'Q+h*'+h+')'
    lib=lib[:lib.index('  return t*(1-t/4')]+'  return t*(1-t/4+h*'+h+');\n}\n'+lib[lib.index('inline T li(T'):]
    base=(SRC/'v6rv.cpp').read_text()
    base=base[base.index('struct Linear'):base.index('std::vector<Point> rule')]
    code=geo+lib+props[props.index('using V='):]+b+base
    code=re.sub(r'(\d|\.)L\b',r'\1Q',code)
    for name in ('log1p','log','sqrt','fabs'):
        code=code.replace(name+'l(',name+'q(')
    code=code.replace('std::isfinite(val)','finiteq(val)').replace('s,X,Y,beta,r);exit','s,(long double)X,(long double)Y,(long double)beta,(long double)r);exit')
    preamble='#include <array>\n#include <cstdio>\n#include <cstdlib>\n#include <quadmath.h>\nusing T=__float128;constexpr T pi=M_PIq;\n'
    main=r"""
int main(){
 for(T angle:{.01Q,.5Q,.99Q}){
  z=angle;t0=sqrtq(z)/(1+sqrtq(1-z));eta=(1+t0)/2;
  for(T X:{.04Q,.37Q,.92Q})for(int s=0;s<6;s++){
   T beta=.46Q,r=.86Q;
   auto j=edge(s,X,beta,r);
   for(T y:{1.e-3Q,1.e-5Q,1.e-7Q,1.e-9Q}) {
     auto g=Br(s,X,y,beta,r,true);
     for(int i=0;i<2;i++) {
       T v=j[i].c+j[i].m*logq(y);
       printf("%.3g %.3g %d %d %.3g %.16g %.16g %.16g\n",(double)z,(double)X,s,i,(double)y,(double)v,(double)g[i+2],(double)((g[i+2]-v)/(1+fabsq(v))));
     }
   }
  }
 }
}
"""
    (BUILD/'probes.cpp').write_text(preamble+code+main)
    subprocess.run(['g++','-O2','-march=native','-std=gnu++17',str(BUILD/'probes.cpp'),'-lquadmath','-o',str(BUILD/'probes')],check=True)

if __name__=='__main__':
    probes(*write_base())
