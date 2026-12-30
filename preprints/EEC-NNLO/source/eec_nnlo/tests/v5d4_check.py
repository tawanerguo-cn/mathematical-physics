"""Reproducibility checks for the finite D4 evaluator. Run after src/v5d4_build.py."""
from pathlib import Path
import sys,json,subprocess
from fractions import Fraction
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from v5d4_exact import coeff
from v5d4_ct import sd,e31,project
from v5d4_scan import req,work
from v5d4_record import moment

def main():
    t=sp.Symbol('rho')
    # two different calculations: analytic moments vs complex contour & real cubature
    for k,(v,d) in enumerate(zip(coeff(),[*sd(),e31(320)[1]])):
        np.testing.assert_allclose([float(v.coeff(t,i)) for i in range(-3,1)],d,rtol=0,atol=[1e-12,1e-12,4e-8][k])
    source=r'''
#include "v5d4.hpp"
int main(){
 T a,b,c,d,e,f;
 while(scanf("%Lf%Lf%Lf%Lf%Lf%Lf",&a,&b,&c,&d,&e,&f)==6){
  T G,M,H,G1,M1,H1;
  tree(a,b,c,d,e,f,b*e-c*d,G,M,H);
  tree(a,c,b,e,d,f,b*e-c*d,G1,M1,H1);
  T Q=(uc(a,b,c,d,e,f)+uc(a,d,e,b,c,f)+uc(a,c,b,e,d,f)+uc(a,e,d,c,b,f))/64;
  printf("%.17Lg %.17Lg\n",(Q+M*(19.L/2+31.L/9-2.L/3*logl(f)-.75L*logl(b*c*d*e)))/4,(H+H1)/8);
 }
}'''
    code=work/'kernel_check.cpp'
    code.write_text(source)
    exe=work/'kernel_check'
    subprocess.run(['c++','-I'+str(ROOT/'src'),'-I'+str(work),'-DEXTENDED','-O2',str(code),'-o',str(exe)],check=True)
    val=json.loads((ROOT/'results/v5ad4.json').read_text())
    for col,key in enumerate(['q','g']):
        for row in val[key]:
            data=' '.join(str(float(Fraction(x))) for x in row['S'])+'\n'
            result=float(subprocess.check_output([exe],text=True,input=data).split()[col])
            np.testing.assert_allclose(result,float(row['cdr']),rtol=1e-11,atol=1e-11)
    D=json.loads((ROOT/'results/v5d4.json').read_text())
    np.testing.assert_allclose(project(.5,640),D['points']['.5']['CT'],rtol=1e-12,atol=1e-10)
    np.testing.assert_allclose(moment(6,6),[-8.494445246458881,-6.155985277653695,-14.65043052411258],rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(req('.5',8,1,-2,.002),D['delta_check']['R_B']['0.002'],rtol=1e-6,atol=1e-6)
    p=np.array(D['points']['.5']['n12']['R_minus_CT'])
    assert np.max(np.abs(p[:,:3]))<.005
    print('v5d4 pass: Laurent coefficients, CDR points, direct moment, fixed-angle boundary, pole residual')
if __name__=='__main__':main()
