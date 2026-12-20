"""Exact longitudinal PS finite part, generated with the shared PS Hermite machinery.
Run from project root with PYTHONPATH=build/lib python src/longps_generate.py
"""
import json
from pathlib import Path
from types import FunctionType
from collections import defaultdict
from endpoints_ps import rational as transverse
ROOT=Path(__file__).resolve().parents[1]

def rational(A,U,r,K,H):
    """Coefficients for (4/3)*GL=4*F-2*(4/3)*G through the finite part.
    C multiplies K_nu, B multiplies K_(nu+1), D starts at nu^-1.
    """
    T2=2*A*r**2
    cf=[A+2*(1-A)/A,-T2*U**2/H-A/2]
    bf=[2*r*(2-A)-T2*U*(2*r-K)/H]
    df=[(U-2)/A,(K-2*U-2*A*r-r)/A+T2*(K-U)/H-A/(2*U)]
    g=transverse(A,U,r,K,H)
    return tuple([4*f-2*t for f,t in zip(fv,tv)] for fv,tv in zip((cf,bf,df),g))

def firststage(kind):
    # Mirrors the order 0 and 1 inputs of ps_generate.firststage.
    # Add back +5/3 ln's offset before Hermite reduction.
    import ps_generate as p
    a,w,z,f,rho,V,A,L=p.a,p.w,p.z,p.f,p.rho,p.V,p.A,p.L
    U=a*z*w*A/L
    r=a*f*L/A
    J=3*a**4*w*w*f*V/(2*(1-z*w)*L)
    c,b,d=rational(A,U,r,a*(1+rho),a*a*V**2)
    p0,p1=[J*x/U for x in c]
    q0=J*b[0]/(a*V)
    d0,d1=[J*x for x in d]
    h=defaultdict(p.Fr)
    if kind==0:h['']=p0+d0
    elif kind==1:
        h.update({'':p1+d1+5*(p0+d0)/3,'c':2*p0,'r':-p0-q0,'g':p0+d0})
    else:raise NotImplementedError('only residue and finite part are needed')
    out=defaultdict(p.Fr)
    for m in reversed(p.words):
        if not h[m]:continue
        primitive=p.ZERO
        for (j,k),val in p.split(h[m],0).items():
            if k==-1:out[j,m]+=val
            else:primitive+=val*(a-p.poles[0][j])**(k+1)/(k+1)
        if primitive:
            out[-1,m]+=primitive.at(0,p.one)
            out[-2,m]-=primitive.at(0,p.ZERO)
            for n,q,coef in p.edges(m):
                co=sum(s/(a-p.poles[0][j]) for j,s in p.logs[q][1].items())
                h[n]-=primitive*coef*co
    return {k:v for k,v in out.items() if v}

def bind(func, **names):
    """Reuse unchanged pure reducers with isolated data, no module-global mutation."""
    return FunctionType(func.__code__,dict(func.__globals__,**names),func.__name__,func.__defaults__,func.__closure__)

def generate():
    import ps_generate as p
    import ps_hpl_reduce as red
    names,mat=p.pure()
    assert [list(k) for k in names]==red.base
    assert [list(k) for k in mat]==red.src['connection']
    generate_gpl=bind(p.generate,firststage=firststage)
    gpl={str(kind):generate_gpl(kind) for kind in (0,1)}
    generate_hpl=bind(red.generate,src=gpl)
    result=[generate_hpl(j) for j in (0,1)]
    # Residue equals the independently generated transverse residue, with no fitted rescaling.
    baseline=json.loads((ROOT/'results/ps_hpl.json').read_text())[0]
    assert json.loads(json.dumps(result[0],default=int))==baseline
    (ROOT/'results/longps_hpl.json').write_text(json.dumps(result,default=int,separators=(',',':'))+'\n')
    gpl.update({'basis':names,'connection':mat})
    (ROOT/'results/longps_gpl.json').write_text(json.dumps(gpl,default=int,separators=(',',':'))+'\n')
    return result

if __name__=='__main__':generate()
