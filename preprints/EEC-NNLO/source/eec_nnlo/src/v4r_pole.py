"""Exact full-angle check of every possible epsilon^-5 sector residue."""
from v4r_orders import summary
from v4r_project import ZERO,add,mul,Q,serial,write
from v4r_series import parts,power_table,F,fmpq_mpoly_ctx,prod
from collections import defaultdict,Counter
C=fmpq_mpoly_ctx.get(tuple('abcdez'))
one=C.constant(1)
z=C.gens()[-1]
def raw(v,target):
    return C.from_dict({k:c for k,c in v.terms() if all(n<=u for n,u in zip(k,target))})
def slicez(v,target):
    out=Q()
    for k,c in v.terms():
        if k[:5]==target:out[int(k[5])]=c
    return out
def raiseq(p,r):
    return (p**r,Q([1])) if r>=0 else (Q([1]),p**(-r))
def extract(row,num,den,parents,e,f,mat,target,slope):
    a,b,c,m,t,g,k,j,l,o=row
    u,v,r,s=parents
    assert (k,j)==(0,2) and den[0]!=0
    values=[C.term(1,tuple(map(int,v0))+(0,)) for v0 in mat[:9]]
    pols,signed=parts(values,e,f,z)
    shifts,exps=power_table(row,parents,F(1))
    coeff=5*e**l*f**(j-l)*F(num[0],den[0])/prod(-s0 for s0 in slope)
    fac=mul((Q([0,1])**c*coeff,Q([1])),raiseq(Q([1,-1]),2+a+m+l-u-r))
    jet=raw(signed**o,target)
    for i,(poly,w) in enumerate(zip(pols,exps)):
        if w==0:continue
        if i<5:poly//=C.term(1,tuple(map(int,mat[9+i]))+(0,))
        unit=raw(poly,target)
        c0=raw(unit,(0,)*5)
        assert c0
        delta=unit-c0
        p=one
        ans=one
        n=0
        binom=F(1)
        while n<sum(target):
            p=raw(p*delta,target)
            if not p or w==n:break
            binom*=F(w-n)/(n+1)
            ans=ans*c0+binom*p
            n+=1
        if c0!=one:
            assert F(w).q==1
            fac=mul(fac,raiseq(slicez(c0,(0,)*5),int(w)-n))
        jet=raw(jet*ans,target)
        if not jet:return ZERO
    return mul(fac,(slicez(jet,target),Q([1])))
def run():
    vals=defaultdict(lambda:ZERO)
    count=Counter()
    nz=Counter()
    def check(tag,part,ir,e,f,mat,target,slope):
        v=extract(*part['rows'][ir],part['parents'],e,f,mat,target,slope)
        vals[tag]=add(vals[tag],v)
        count[tag]+=1
        if v[0]:nz[tag]+=1
    summary(check)
    obj=dict(note='Exact epsilon^-5 residues before any virtual contribution. Nonzero rational rows would use ascending powers of z.',candidates=count,nonzero=nz,residues={k:serial({(0,):v}) for k,v in vals.items()})
    write('v4r_pole.json',obj)
    print(obj)
    return obj
if __name__=='__main__':run()
