"""Reduction to zeta values of the first C-parameter moment at leading nf."""
from moments_gpl import shuffle,root
import sympy as s
from functools import lru_cache
import json
R=s.Rational
Z,T,U=map(s.zeta,[2,3,4])
finite={(0,1):-Z,(0,0,1):-T,(0,1,1):T,
        (0,0,0,1):-U,(0,0,1,1):U/4,(0,1,0,1):3*U/4,(0,1,1,1):-U,
        (-1,0):-Z/2,(-1,0,0):3*T/4}
@lru_cache(None)
def at_one(w):
    """Reg G(w;1) with kernels da/(a-b)."""
    if w in finite:return finite[w]
    if w[0]==1:mix=shuffle((1,),w[1:])
    elif w[-1]==0:mix=shuffle((0,),w[:-1])
    else:raise KeyError(w)
    return -sum(c*at_one(u) for u,c in mix.items() if u!=w)/s.Integer(mix[w])
def coeffs():
    data=json.loads((root/'data/moments_gpl.json').read_text())
    vals=[s.expand(s.sympify(c)+sum(s.Rational(f)*at_one(tuple(w)) for w,f in g))
          for c,g in data]
    A,J,K=vals
    B=R(2,3)*(J-R(5,3)*A)
    C=R(4,9)*(2*K-R(10,3)*J+(R(25,9)-2*Z)*A)
    ps_ss=list(map(s.expand,[A,B,C]))
    pp=[R(7,6),-R(521,108),R(19589,972)-R(14,81)*s.pi**2+4*T/3]
    total=[s.expand(u+v) for u,v in zip(ps_ss,pp)]
    return dict(raw=vals,PS_SS=ps_ss,PP=pp,total=total)
if __name__=="__main__":
    results=coeffs()
    for key,expr in results.items():print(key,expr,[x.evalf(35) for x in expr])
    (root/'results/moments_exact.json').write_text(json.dumps({k:[dict(exact=str(q),decimal=str(q.evalf(50))) for q in z] for k,z in results.items()},indent=2))
