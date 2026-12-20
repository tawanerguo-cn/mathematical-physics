"""Direct cut three-body Dalitz quadrature with normalized Bernstein windows.
Weights are 9*binom(8,k)*z^k(1-z)^(8-k) times 6z(1-z) against the EEC.
"""
import argparse,csv
from pathlib import Path
import numpy as np
from reference_vv import LD,ThreeBody,OUT,ROOT
from reference_vv_mom import restricted_mesh
from nsref import colors,read_vv_moments

def smooth(amp,n,y0):
    I=np.zeros((14,6),dtype=LD)
    powers=np.arange(9)
    c=np.array([1,8,28,56,70,56,28,8,1],dtype=LD)
    for j in range(3):
        # Invariants big, middle, small. j fixes which is y23.
        bmin=2*y0/(1-y0) if j==2 else 0
        for b,wb in restricted_mesh(n,bmin):
            amin=[0,y0/(1-y0*(1+b)),y0/(b*(1-y0)-y0)][j]
            for a,wa in restricted_mesh(n,amin):
                big=1/(1+a+a*b)
                inv=np.array([big,a*big,b*(a*big)])
                assert inv[j]>=y0
                xi=np.array([inv[1]+inv[2],inv[2]+big,inv[1]+big])
                z=(inv*xi/np.prod(xi))[:,None]
                weights=np.prod(inv)*xi/np.prod(xi)
                moment=weights@z**powers[:5]
                beta=27*c*(weights@(z**powers*(1-z)**(8-powers)))
                S=np.zeros(6,dtype=LD)
                for l in range(3):
                    if l==j: continue
                    y,w=inv[l],inv[j]
                    S+=(amp(y,w)+amp(w,y)).sum(axis=0)[:6]
                I+=np.outer(np.r_[moment,beta],S)*(a*big**3*wa*wb/8)
    I*=colors()
    np.testing.assert_allclose(I[5:].mean(axis=0),3*I[0],rtol=1e-12)
    return I

def run(directory):
    amp=ThreeBody(directory/'vv_orig.so')
    with (OUT/'nsref_vv_beta.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['y0','n','mode','k',*'ABCDEF'])
        for delta in ('1e-6','1e-7'):
            for n in (14,20):
                I=smooth(amp,n,LD(delta))
                if delta=='1e-6':
                    np.testing.assert_allclose(I[:5],read_vv_moments(n),rtol=2e-9)
                for i,row in enumerate(I):
                    mode='moms' if i<5 else 'beta'
                    writer.writerow([delta,n,mode,i if i<5 else i-5,*row])
                print(delta,n,'I0',I[0],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',nargs='?',type=Path,default=ROOT/'refs'/'reference')
    run(p.parse_args().directory.resolve())
