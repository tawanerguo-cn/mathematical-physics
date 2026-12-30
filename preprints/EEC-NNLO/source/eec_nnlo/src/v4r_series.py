"""Meromorphic sector operator for all 26 remaining PP FAf pairs.
Finite Taylor layers in a common auxiliary parameter at rational h,z.
The Beta normalizations and nonrational constant powers are kept separate.
"""
from v4r_fan import ROOT,json,fmpq_mpoly_ctx
from flint import fmpq as F
from math import prod
from functools import lru_cache
C=fmpq_mpoly_ctx.get(tuple("abcde"))
one=C.constant(1)
@lru_cache(None)
def read(name):
    return json.loads((ROOT/'results'/name).read_text())
def chart(axes,path):
    values=[one]*9
    cols=list(C.gens())
    for i,j in reversed(list(zip(path[::2],path[1::2]))):
        cols[int(j)]=cols[int(j)]*cols[int(i)]
    for k,v in zip(axes,cols):values[k]=v
    return values
def parts(values,e,f,z):
    X,P,Q,T,S,L,N,H,J=values
    d=1-z
    D=X+P+Q
    Z=d*(X+P)+Q
    R=d*X+P+Q
    U=X+P
    V=P+Q
    D1=X*(T+S)+P*S
    D2=Q*R*(T+S)+d*P*S*D
    a=L*d*X*D*T
    b=N*Q*R*T
    m=S*((1-e)*L*d*U*D+(1-f)*N*V*Z)
    det=m*m+2*m*(a+b)+4*a*N*Q*T*(z*P if e==f else Z)
    W=J*(a+b+m)**2+H*det
    return [U,V,D1,D2,W,D,Z,R,T+S,H+J],Z-z*P
def power_table(row,parents,h):
    a,b,c,m,t,g,k,j,l,o=row
    u,v,r,s=parents
    # Raw chart exponents, before the Jacobian.
    base=[2*h+a+c+l,2*h-1+m,2*h+b+c+j-l,2*h-1+t+j,h-1+g,l,j-l,F(1+j,2),h-2+k+F(j,2)]
    powers=[-u,-v,-r,-s,-1-F(j,2),1-2*h-b-c+l+v+s,1-4*h-a-b-c-m+u+r+s,b+j-l-o,2-3*h-t-g+r+s,F(1-j,2)-h-k]
    return base,powers
def strip(poly):
    lo=tuple(map(min,zip(*poly.monoms())))
    unit=poly//C.term(1,lo)
    assert unit[(0,0,0,0,0)]>0
    return lo,unit
def rational(poly,x):
    return sum(c*x**i for i,c in enumerate(poly))
def sector(tag,ir,ia,ic,ip,h,z):
    src=read('v4r_sector.json')['pairs'][tag]
    row,num,den=src['rows'][ir]
    e,f=src['axes'][ia]
    fan=read('v4r_fan.json')
    vals=chart(fan['charts'][ic],fan['fans'][f'{e},{f}'][ic][ip])
    products,signed=parts(vals,e,f,z)
    a,b,c,m,t,g,k,j,l,o=row
    u,v,r,s=src['parents']
    shift,exps=power_table(row,src['parents'],h)
    sh=[F(0)]*5
    for val,w in zip(vals,shift):
        for i,n in enumerate(val.monoms()[0]):sh[i]+=(w+1)*int(n)
    units=[]
    for p,w in zip(products,exps):
        lo,y=strip(p)
        for i,n in enumerate(lo):sh[i]+=w*int(n)
        if w:units.append((y,F(w)))
    coeff=4*e**l*f**(j-l)*z**c*(1-z)**(a+m+l-u-r)*rational(num,1-h)/rational(den,1-h)
    return dict(indices=sh,units=units,numerator=signed**o,
                rational=coeff,global_power=2*h,inv_beta=[(2*h,h),(F(3+j,2),h-1+k+F(j,2))],values=vals)
def moments(pol,sh):
    f=F(0)
    for v,w in pol.terms():f+=w/prod(s+int(n) for s,n in zip(sh,v))
    return f
def layers(tab,depth):
    # Return partial sums as exact rationals plus the prefactor list.
    powers=[]
    coeffs=[]
    for unit,v in tab['units']:
        c0=unit[(0,0,0,0,0)]
        c1=sum(unit.coeffs())
        scale=(c0+c1)/2
        coeffs.append((scale,v))
        powers.append((one-unit/scale,v))
    q=[tab['numerator']]
    out=[moments(q[0],tab['indices'])]
    y=[]
    for n in range(1,depth+1):
        y.append(sum((v*p**n for p,v in powers),C.constant(0)))
        q.append(-sum((Y*Q for Y,Q in zip(y,reversed(q))),C.constant(0))/n)
        out.append(out[-1]+moments(q[-1],tab['indices']))
    return coeffs,out
if __name__=='__main__':
    pars=('1_6',0,0,0,0,F(15,4),F(1,2))
    tab=sector(*pars)
    c,out=layers(tab,3)
    print([(str(x),str(v)) for x,v in c])
    print(list(map(float,out)))
