"""Evaluate the integrals of individual Legendre Q residues exactly before summing."""
from mpmath import mp
from math import comb
from abss_series import Jet,data
from abmom import ROOT
import json,sympy as s

def finite(N,kind='ss'):
    t=Jet(0,1)
    R1=Jet(mp.zeta(2),-3*mp.zeta(3),21*mp.zeta(4)/4)
    sums=mp.zeros(3,1)
    for n,val in data(N,kind):
        p=n+t
        L=p*(p-1)
        R1=2/((p-1)*(p-1))-R1
        R2=1-L*R1
        R3=(1-(L-2)*R2)/4
        mult=val*(2*p-1)/3
        moment=mp.matrix([(mult*x)[2] for x in [1/L-R1,R1-R2,R2-R3]])
        sums+=moment
        yield n,sums

def run(sizes=(32,64,128,150,256,512,1024),dps=75,width=8):
    mp.dps=dps
    ref=mp.matrix([mp.mpf(str(s.sympify(row['total']).evalf(dps))) for row in json.loads((ROOT/'results/abmom_higher.json').read_text())])
    out={'dps':dps,'binomial_width':width,'residue_cut':{}}
    previous=[]
    for n,total in finite(max(sizes)):
        previous=([total]+previous)[:width+1]
        if n in sizes:
            smooth=sum((comb(width,k)*x for k,x in enumerate(previous)),mp.zeros(3,1))/2**width
            out['residue_cut'][n]=dict(raw=list(map(str,total)),raw_minus_GPL=list(map(str,total-ref)),smooth_minus_GPL=list(map(str,smooth-ref)))
            print(n,mp.nstr((total-ref)[0],8),*[mp.nstr(v,12) for v in smooth-ref],flush=True)
    (ROOT/'results/abmom_spectral.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':run()
