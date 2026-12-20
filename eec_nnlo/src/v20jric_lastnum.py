"""Checks of collision moments and a convergent series for remaining Euler words."""
from v20jric_lastbnd import *
from v20jetone_exact import word_numeric
from mpmath import mp
def verify():
    ns=0
    for j,D in [(1,1),(1,-1),(2,4)]:
        # Insert K=4b int y^(4b)/(1+xi-y) dy or -4b int y^(4b)/(xi+y) dy.
        G=reg(gamma(((1,D),(1,-D)))[1])
        if j==1:
            V=reg(gamma(((1,4),(1,D)),((1,4+D),))[1])
            A=[-s.Rational(4,D*D)*q for q in multi(G,V)]
            W=V.copy();W[0]-=1
            B=multi(G,W)
            B=[q/s.Integer(D)for q in B]
        else:
            A=[s.Rational(4,D*(4+D))*q for q in G]
            W=[s.S.Zero,s.S.Zero]+[(-1)**k*s.zeta(k)*(4**(k-1)-(4+D)**(k-1)) for k in range(2,N+1)]
            B=[q*(-s.Rational(4,D))for q in multi(G,W)]
        for a,q in zip((A,B),psi(j,D)):
            for i,(v,x)in enumerate(zip(a,q)):
                assert not s.expand(v-x[1]),(j,D,i,v,x[1])
                ns+=1
    print('checked',ns,flush=True)
    return ns
def numeric():
    mp.dps=72
    data=json.loads((results/'v20jric_last_det1_angular.json').read_text(encoding='utf8'))
    vals=[s.sympify(data[str(i)])for i in range(-6,2)]
    syms=sorted(set().union(*(a.free_symbols for a in vals)),key=str)
    G={}
    for x in syms:
        w=tuple(-1 if t=='M'else int(t)for t in str(x)[1:])
        g=word_numeric(w,300)
        assert abs(g-word_numeric(w,245))<mp.mpf('1e-67')
        G[x]=s.Float(str(g),68)

    out=dict(scope='Diagnostic only. Additional FAA, detector 02, cut 1 only. The v projection is excluded.',
             powers=list(range(-6,2)),numbers=[str(s.N(x.subs(G),41))for x in vals],
             euler={str(x):str(y)for x,y in G.items()},collision_checks=verify())
    print(out['numbers'])
    (results/'v20jric_last_det1_angular_numeric.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':numeric()
