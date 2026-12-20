"""Exact scalar projection of the m=7 trace after the two-dimensional bubble IBP."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
import json
from collections import defaultdict,Counter
from flint import fmpq_mpoly_ctx as ctx,fmpq_poly as P,fmpq as Q
from v20input import results

def run():
    raw=json.loads((results/'v20backfan_seven.json').read_text())
    L=ctx.get(('b','t','u'));b,t,U=L.gens();one=L.constant(1)
    def pol(x):return sum((v*b**i for i,v in enumerate(x)if v),L.constant(0))
    common=P([1])
    for key,(_,q)in raw:
        r=P([Q(a) for a in q])
        common=common*(r//r.gcd(common))
    mt=min(x[1]for x,y in raw);mu=min(x[2]for x,y in raw)
    N=defaultdict(lambda:L.constant(0))
    for (c,s,u,X,H,B,C,E,F,G),(p,q)in raw:
        den=P([Q(a)for a in q]);num=P([Q(a)for a in p])
        a=pol(num*(common//den))*t**(s-mt)*U**(u-mu)*(1+t)**(B+1)*(1+U)**(C+1)*(t+U)**(E+1)*(1+t+U)**(F+1)
        if H==-1 and X==-1:N[c,'massless']+=a*(1+U)**2
        if not G:continue
        assert G==-1
        if H in (-1,1):a=-a
        else:assert H==0
        if X==0:N[c,'tadpole']+=a*(1+U)**2
        elif X==-1:N[c,'bubble']+=a*(1+U)**2
        elif X==-2:
            N[c,'bubble']+=a*(2*b-1)*(1-U)
            N[c,'tadpole']+=a*2*b
        else:raise ValueError
    D=pol(common)*t**(-mt)*U**(-mu)*(1+t)*(1+U)**3*(t+U)*(1+t+U)
    out=[]
    for (c,k),n in sorted(N.items()):
        if not n:continue
        r=n.gcd(D)
        u,v=n//r,D//r
        z=L.constant(list(v.terms())[-1][1])
        u=u//z;v=v//z
        num=u.subs({'t':-1})
        den=v.derivative('t').subs({'t':-1})
        if not v.subs({'t':-1}):
            assert den
            assert not (num.derivative('u')*den-num*den.derivative('u'))
            assert k in ('bubble','massless')
            v0=v//(1+t)
            print(c,k,'num',num.factor(),'den',den.factor(),flush=True)
            out.append([c,k,str(u),str(v),str(num),str(den)])
        else:
            v0=v
            out.append([c,k,str(u),str(v),None,None])
        assert len({int(z[1])for z,w in v0.terms()})==1
    (results/'v20backfan_seven_reduce.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
