"""FAf, bare CDR PP, primary P current versus S,T or P.
Exact angular projection at fixed p1,p2 in the M=345 rest frame.
"""
from collections import defaultdict
from functools import lru_cache
from math import prod,comb
from pathlib import Path
import json
from flint import fmpq_mpoly_ctx, fmpq as F
import cdrq5 as q
from mi3_reduce import mul,scale,add,simp,beta,shift,Q,ONE,ZERO,serial
ROOT=Path(__file__).resolve().parents[1]
Ctxt=fmpq_mpoly_ctx.get(tuple("ACERmtuLkij"))
A,C,E,R,m,t,u,L,k,i,j=Ctxt.gens()
B=C+E
X=t*u*A;Y=t*L
s=m*(1-t)
x=A-X;y=B-Y
a=x-2*(1-t)*A*u;b=y-2*(1-t)*L
S=(R,(x+i)/2,(x-i)/2,X,(y+j)/2,(y-j)/2,Y,s,m*t*k,m*t*(1-k))
Gram=((x*x-a*a,x*y-2*s*R-a*b),(x*y-2*s*R-a*b,y*y-b*b))
z0=Ctxt.constant(0)
@lru_cache(None)
def wick(p,r):
    if p+r==0:return Ctxt.constant(1)
    if (p+r)%2:return z0
    if p:
        return (Gram[0][0]*(p-1)*wick(p-2,r) if p>1 else z0)+(Gram[0][1]*r*wick(p-1,r-1) if r else z0)
    return Gram[1][1]*(r-1)*wick(0,r-2)
@lru_cache(None)
def Lmean(degree,n):
    return comb(degree,2*n)*(C*u+E*(1-u))**(degree-2*n)*(4*C*E*u*(1-u))**n
@lru_cache(None)
def weight(p,r,n,deg,f,g):
    # (2k-1)^deg [4k(1-k)]^r /(2h)_r with step 2 for Wick contractions
    # and (1/2)_n/(h)_n from the azimuth of p5.
    pol=ZERO
    for l in range(deg+1):
        pol=add(pol,scale(beta(1,1,r+f+l,r+g),comb(deg,l)*(-1)**(deg-l)*2**l))
    factor=prod(F(2*d+1,2) for d in range(n))*2**r
    return mul(pol,(Q([4,-2])**p*factor,shift(1,r)[0]*shift(1,n)[0]))
def swapden(d,swap):
    return tuple(sorted((w&28)|((w&1)<<1)|((w&2)>>1) if swap else w for w in d))
def numerator(r,s,swap,colour):
    data=q.load()
    i,j,idx,mom,sign,den,w=next(row for row in data['pairs'] if tuple(row[:2])==(r,s))
    D=defaultdict(q.new)
    for power,v,n in data['kernels'][idx]:
        D[power]+=prod(q.dot(mom[e],mom[f]) for e,f in v)*int(sign*n*w[colour])*F(1,128)
    args=tuple(S[o] for o in ([0,4,5,6,1,2,3,7,8,9] if swap else range(10)))
    return {p:t.compose(*args) for p,t in D.items() if t},swapden(den,swap)
def angles(r,s,swap=False,colour=1,twoaxes=False):
    pol,den=numerator(r,s,swap,colour)
    projected=defaultdict(lambda:z0)
    for p,H in pol.items():
        groups=defaultdict(lambda:z0)
        for v,w in H.terms():
            l,n,o=v[8:]
            groups[l,n,o]+=Ctxt.term(w,v[:8]+(0,0,0))
        for (l,n,o),h in groups.items():
            for e in range(n+1):
                for f in range(o+1):
                    if (e+f)%2:continue
                    nw=(e+f)//2
                    mid=h*comb(n,e)*comb(o,f)*a**(n-e)*b**(o-f)*wick(e,f)
                    if not mid:continue
                    if twoaxes:
                        projected[p,nw,0,n+o-e-f,l-den.count(20),-den.count(24)]+=mid
                        continue
                    for power in range(mid.degrees()[7]+1):
                        v0=Ctxt.from_dict({v[:7]+(0,)*4:w for v,w in mid.terms() if v[7]==power})
                        if not v0:continue
                        for d in range(1+power//2):
                            projected[p,nw,d,n+o-e-f,l-den.count(20),-den.count(24)]+=v0*Lmean(power,d)
    out=defaultdict(lambda:ZERO)
    for fun,ps in projected.items():
        coef=weight(*fun)
        if not coef[0]:continue
        for v,w in ps.terms():
            aa,cc,ee,rr,mm,tt,uu=v[:7]
            # AE=mR; replace E only in the final energy projection.
            ns=den.count(20)+den.count(24)
            key=aa-den.count(17),cc,ee,rr,mm-den.count(12)-den.count(28)-ns,tt-den.count(17)-ns,uu-den.count(17),-den.count(12)
            if twoaxes:
                key=tuple(map(int,(aa,cc+ee+v[7],rr,mm-den.count(12)-den.count(28)-ns,tt-ns,uu,v[7],-den.count(12))))
                # Before taking the azimuth C,E occur only as B=C+E.
                # Setting E=0 evaluates the B polynomial at B=C.
                if ee:continue
            out[key]=add(out[key],scale(coef,w))
    if not twoaxes:assert not set(den)-{12,13,17,20,24,28,29,30}
    return {k:v for k,v in out.items() if v[0]},den
def project(r,s,swap=False,colour=1):
    tab,den=angles(r,s,swap,colour)
    out=defaultdict(lambda:ZERO)
    n=den.count(29);v=den.count(30)
    for (ia,ic,ie,ir,im,it,iu,ic1),factor in tab.items():
        assert den.count(13)==0
        h=mul(beta(2,1,it,ic1),beta(1,1,iu,0))
        # z^l * (1-z)^(2h+j) * G(a,b,d) where (a,b,d)=(2h+ai,2h+bi,2h+di)
        key=ie+ir,ia+im-n,1+ia+ir,im+ie,1+ic+ie+ir,n,v
        out[key]=add(out[key],mul(h,factor))
    return {k:v for k,v in out.items() if v[0]}
def write(path,obj):
    (ROOT/'results'/path).write_text(json.dumps(obj,default=int,separators=(',',':'))+'\n')
def run():
    rows={}
    for r in (0,5):
        for s in range(6,16):
            ans=project(r,s,r==5)
            rows[f'{r}_{s}']=serial(ans)
            print(r,s,len(ans),flush=True)
    for s in range(6,16):
        assert rows[f'0_{s}']==rows[f'5_{6+(s-6+5)%10}'],s
    write('v4r_angles.json',dict(note='A1,B3 vs both S,T currents in FAf. Pairs include signs, /128, 2 Re. Indices l,j,ai,bi,di,n,v. Rational in epsilon, ascending.',pairs=rows))
if __name__=='__main__':run()
