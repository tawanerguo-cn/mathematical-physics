"""Re-evaluate the angular master table and prove the two radial residues."""
from v20four_reduction import *
from v20four_sphere import R,Jet,ctx,events,angular
import v20four_sphere as sph

def project(z,k,t):
    xx,yy,G,U,V,mass,J=events(z,k,t)
    basis=sph.Angular(G,U,V)
    masters=[Jet([1]),basis.pair(5,1,6,1),basis.pair(5,1,10,1),
             *(basis.pair(j,1,7,1)for j in (5,6,9,10)),basis.single(7,1)]
    pows=[[w**i for i in range(25)]for w in (xx,yy,G)]
    def evaluate(p):
        R0=[R(0)for i in range(3)]
        for e,w in p.terms():
            i,j,v,h=e[:4]
            if h<=2:R0[h]+=pows[0][i]*pows[1][j]*pows[2][v]*int(w.p)/int(w.q)
        return Jet(R0)
    series=[sum(evaluate(p.num)/evaluate(p.den)*masters[t]for t,p in row.items())for row in load()]
    ref=angular(G,U,V,mass)
    for v,w in zip(series,ref):
        assert all((v[j]-w[j]).contains(0)for j in range(3))
    return max(float(abs(v[j]-w[j]).upper())for v,w in zip(series,ref)for j in range(3))

def boundary():
    def specialize(w,rev=False):
        vals=list(ring.gens())
        if rev:vals[0],vals[1]=vals[1],vals[0]
        vals[2]=vals[0]+vals[1]-1
        return Rat(w.num.compose(*vals),w.den.compose(*vals)).reduce()
    def zero(p):
        p=p.reduce()
        assert p.den.subs({3:0})
        return not p.num
    L=1+2*b
    # m=0 before projection: U=(x-g), V=(y-g); H=g+(U+V)u/U
    # at fixed polar coordinate. The same pair carries the separate Z^b term.
    vals=[1,2*L/g,2*L/(A*B),(L-(A+B)*H)/(g*A),(L-(A+B)*H)/(g*B),
          (L+(A+B)*H)/A,(L+(A+B)*H)/B,H]
    h=1+b
    T=lambda i,j,k:h*(2*i+h*(j*j+k*k)+2*b*j*k)/(j*k)
    T2=T(g,A,B)
    T01=T(A,g,B)+T(B,g,A)
    soft=[4*L*T2,2*L*(T01-T2),0,0]
    col=[(2*L-2*b+b*h/2)*T01,(2*L-2*b+b*h/(2*(1+2*h)))*T2,b*(1-1/(1+2*h))*T2,0]
    out=[]
    for i,row in enumerate(load()):
        def sym(w):return (specialize(w)+specialize(w,True))/2
        S=sym(row.get(1,Rat(0))*vals[1])
        C=sum(sym((m*w*vals[l]).reduce())for l,w in row.items()if l!=1)
        test=[zero(S-specialize(lift(soft[i]))),zero(C-specialize(lift(col[i])))]
        print(i,test,flush=True)
        assert all(test)
        out.append(test)
    return out
if __name__=='__main__':
    ctx.dps=80;ctx.cap=3
    tests=[project(R(z),R(k),R(t))for z,k,t in [('.5','.3','.7'),('.86','.1','.005'),('.21','.92','.99999')]]
    print(tests)
    out=dict(basis_error=tests,soft_collinear_identity=boundary())
    (root/'results/v20four_scalar.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
