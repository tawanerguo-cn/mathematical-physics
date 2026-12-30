"""Adversarial checks on the NNLO EEC beta tails and fourth-order residues."""
from itertools import islice
from math import prod
import json
import sys
from flint import arb, ctx, fmpq as Q, fmpq_poly as Poly
from v20a3 import mfamily, geom, extract, Pull
from v20fast import Block, target_degree, values, accelerated_tail, tail
from v20review import audit, results

def strips():
    """Uniform lower bound at b=21/4, all real parts of alpha in [0,1].

    Only the RV loop UV ray needs the seven inserted powers.
    """
    report={}
    for mode in ('point','mellin'):
        for cut in ('RR','RV','UV'):
            name='v20degrees_'+mode+'_'+cut
            tab=json.loads((results/(name+'.json')).read_text(encoding='utf8'))
            rows=tab['powers']
            assert sum(q[3]for q in rows)==tab['summary']['rays']
            worst=[]
            for w,a,s,count in rows:
                assert s>=0 or (w==0 and s==-2 and cut=='RV')
                t=a+Q(21,4)*s+14*int(s<0)
                if mode=='mellin':
                    t+=min(-2*w,-w)
                    if w<0:assert s>=0
                    if w>0:assert a>=0
                worst.append(t)
            assert min(worst)>=1
            report[name]=dict(n=tab['summary']['rays'],lower=str(min(worst)))
    return report

def ss_support():
    # Recompute the low-dimensional fans by Python double description,
    # independent of the C++ cached cone generator. No valuation lower
    # bound is needed to discard additional forward rays on these cuts.
    from v20fan import rays
    expected={11:{(2,2,-2,-2,-1,-1)},
              17:{(2,2,-2,-2,0,-1,-1),(-1,1,0,1,0,0,0)}}
    report={}
    for i in (11,17):
        f,cached=mfamily('RV',i)
        V=rays(f.P)
        assert V.tolist()==cached.tolist()
        cand=[]
        for j,v in enumerate(V.tolist()):
            mins=[min(sum(a*int(t) for a,t in zip(v,m))for m,c in p.terms())for p in f.P]
            slope=sum(x*y for x,y in zip(f.slope,v))-sum(x*y for x,y in zip(f.rate,mins))
            if v[1]>0 and slope==4*v[1]:cand.append(j)
        assert set(tuple(V[j].tolist())for j in cand)==expected[i]
        cones=Pull(V,f.P)
        assert max(len(set(cand).intersection(K))for K in cones.cones())==1
        report[str(i)]=dict(rays=len(V),cones=len(cones),forward_ids=cand)
    return report

def sharp_face(full=False):
    # A genuine FFA pentagon numerator at the largest possible Taylor order.
    # With --full, regenerate the source and its place in the ordered stream.
    f,V=mfamily('RV',87)
    row=(1,2,1,4,Q(1,8),(1,3,2,1,5,1,1,1,1),(1,3,-1,7,3),
         ((2,(0,0,0,0,0,1)),)+((3,(0,0,1,0,0,0)),)*3+((3,(1,0,0,0,0,0)),))
    if full:
        assert next(islice(f.expanded(),237842,None))==row
    K=next(islice(Pull(V,f.P).cones(),2773,None))
    C,w=geom(f,V[list(K)])
    B=C.block(row)
    assert w[-1]==2 and B.a[-1]==0 and B.slope[-1]==8
    d=4
    blocks=list(extract(B,w,B.dim-1))
    assert len(blocks)==55
    sizes=[]
    # Use a rational slice transverse to the Mellin ray, keeping b formal.
    for x in [tuple(Q(j+1,j+3)for j in range(B.dim-1)),(Q(1),)*(B.dim-1)]:
        def fix(r):
            return prod(t**j for t,j in zip(x,r))
        def slice_tau(p):
            out=[Q(0)]*(d+1)
            for r,y in p.items():
                if r[-1]<=d:out[r[-1]]+=y*fix(r[:-1])
            return out
        def scalar(p):
            return sum(y*fix(r)for r,y in p.items())
        def mul(a,b):
            return [sum(a[i]*b[k-i] for i in range(k+1))for k in range(d+1)]
        # P F' = -p P' F solves F=(P/P0)^(-p) in Q[b][[tau]].
        # This reads the full polynomial, with no partitions or rising factorials.
        expected=[B.factor/w[-1]]+[Poly([])]*d
        for P in B.numer:expected=mul(expected,slice_tau(P))
        mass=[]
        for n,P in enumerate(B.P):
            p=slice_tau(P)
            mass.append(p[0])
            F=[Poly([1])]
            u=Poly([B.power[n],B.rate[n]])
            for k in range(1,d+1):
                F.append(-sum((k-j+u*j)*p[j]*F[k-j] for j in range(1,k+1))/(p[0]*k))
            expected=mul(expected,F)
        actual=Poly([])
        for U in blocks:
            assert U.a==tuple(u-2*v for u,v in zip(B.a[:-1],w[:-1]))
            assert U.slope==tuple(u-4*v for u,v in zip(B.slope[:-1],w[:-1]))
            assert U.rate==B.rate and list(map(scalar,U.P))==mass
            z=prod(scalar(N) for N in U.numer)
            actual+=U.factor*z*prod(m**(o-t)for m,o,t in zip(mass,B.power,U.power))
        assert actual and actual==expected[d]
        sizes.append(actual.degree())
    return dict(cut="RV",family=87,cone=2773,source=237842,color='FFA',
                w=2,degree=d,derivative_terms=len(blocks),b_polynomial_degrees=sizes,
                equal_over_Qb=True)

def tail_check():
    # Net integrand (2+5t+2t^2)/(1+t) and two separate powers with
    # b-dependence, one UV slope -2, two subleading subtraction terms.
    ctx.dps=65
    B=Block('RV',5,Q(3,8),(-2,),(-2,),(5,-2),(2,-1),
            [{(0,):Q(1),(1,):Q(1)},{(0,):Q(1),(1,):Q(2),(2,):Q(1)}],
            [{(0,):Q(1),(1,):Q(2)},{(0,):Q(2),(1,):Q(1)}],Poly([1])).check()
    zeta=arb.pi()**2/6
    a=arb(2).log()-4
    g=arb(Q(15,64)).log()-4
    ref={-1:arb(1)/2,0:a+g/2,1:7+zeta+a*g+(8-19*zeta/2+g*g/2)/2}
    goal=arb('1e-13')
    out={}
    for use,bound in ((False,tail),(True,accelerated_tail)):
        n=target_degree(B,goal,1,use)
        unpadded=values(B,n,1,use,False)
        checks={}
        for k in ref:
            err=abs(unpadded[k]-ref[k])
            lim=bound(B,n,k)
            assert err<lim<goal,(use,k,n,err,lim)
            checks[k]=[err.str(8),lim.str(8)]
        out['mapped' if use else 'ordinary']=dict(N=n,difference_and_bound=checks)
    return out

def main():
    old=(ctx.dps,ctx.cap)
    try:
        ctx.cap=max(ctx.cap,12)
        ref=json.loads((results/'v20review.json').read_text(encoding='utf8'))
        assert json.loads(json.dumps(audit()))==ref
        a=sharp_face('--full' in sys.argv)
        b=tail_check()
        out=dict(face=a,tail=b,strip=strips(),secondary_support=ss_support())
        print(json.dumps(out,indent=2))
        if '--save' in sys.argv:
            (results/'v20review_cross.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    finally:
        ctx.dps,ctx.cap=old
if __name__=='__main__':main()
