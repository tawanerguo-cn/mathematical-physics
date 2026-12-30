"""Pointwise reference using original unshifted matrix and 75-digit scalar functions."""
import json
from fractions import Fraction
from mpmath import mp
from si3check import read,fmpq
import si3spectrum as G
from singlet_box import easy,hard,triangle
def R(x):
    a=Fraction(x)
    return fmpq(a.numerator,a.denominator)
def real(x):
    return mp.mpf(int(x.numerator))/int(x.denominator)
def reference(M,z,p,r):
    z,p,r=map(R,(z,p,r))
    q=(1-p)/(1-z*p); x=r*p;y=r*q
    args=(x,y,z)+(0,)*8
    z,p,r,x,y=map(real,(z,p,r,x,y));s=x*y*z;v=1-x-y+s;t=1-y;u=1-x
    I=triangle(v,s,1)
    def B(t):
        return hard(s,t,v,1,I)-((s-v-1)/2+v/t)*I
    V=[1,mp.log(v),mp.log(s),mp.log(t),mp.log(u),easy(t,u,v,1),B(t),B(u),I]
    D=[1,mp.log1p(-v/t)+mp.log1p(-v/u)-mp.log1p(-v/(t*u)),
         mp.log1p(-v/t)-mp.log(s)/2,mp.log1p(-v/u)-mp.log(s)/2,
         2*mp.atanh((x+y-2*s/r)/(1+s-v))/(x+y-2*s/r)]
    return mp.fsum(real(a.p(*args)/a.q(*args))*V[i]*D[j]
        for i,row in enumerate(M) for j,a in enumerate(row))
def main():
    mp.dps=75;M=read()
    G.compile()
    cases=[('.5','.35','.8'),('.01','.0001','.007'),('.000001','.49','.68'),
           ('.99','.908','.775'),('.9999','.976','.9'),('.999999','.998','.98'),
           ('.001','.19','.999999999'),('.95','.61','.000000001')]
    rows=[]
    for z,p,r in cases:
        q=mp.mpf(G.points(z,[(p,r)])[0])
        A=reference(M,z,p,r)
        err=abs(q-A)/(1+abs(A))
        print(z,p,r,mp.nstr(A,15),mp.nstr(q,15),mp.nstr(err,5))
        rows.append(dict(z=z,p=p,r=r,unshifted75=str(A),shifted128=str(q),scaled_error=str(err)))
    (G.ROOT/'results/si3precision.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
