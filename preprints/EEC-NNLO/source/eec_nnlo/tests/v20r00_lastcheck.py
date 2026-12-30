"""Independent last-ray tests using the beta function and a finite logarithm."""
from v20raypush import Stage,Mat,Set,fkey,ring
from v20r00_terminal import G1,close4,s
from v20r00 import mzv,expgen,results,json
from v20jetone_exact import periods

def check():
    N=4
    z=mzv(N)
    x=ring().gens()[0]
    D={fkey(t):Mat([[v]])for t,v in [(x,1),(x+1,-2),(x-1,0),(x+2,0)]}
    stage=Stage(D,(0,))
    h=Mat(N+1,stage.dim)
    h[0,0]=1
    y=close4(stage,z.base,z,h)
    E=periods(N)
    v=[]
    for p in y:
        r=s.sympify(p).replace(lambda t:t.func==G1,lambda t:E(tuple(map(int,t.args))))
        v.append(s.expand(r))
    # b B(b,b) = 2 Gamma(1+b)^2 / Gamma(1+2b)
    ref=[2*t for t in expgen(lambda n:2*(-1)**n-(-2)**n,N)]
    assert all(s.expand(a-b)==0 for a,b in zip(v,ref))
    for k in D:D[k]=Mat([[0]])
    st=Stage(D,(0,));h=Mat(N+1,st.dim)
    h[0,st.keys.index(fkey(x+2))]=1
    y=close4(st,z.base,z,h)
    assert s.expand(y[1]-G1(-2)+G1(-s.S.Half))==0
    assert not any(y[2:])and not y[0]
    # G(-2;1)-G(-1/2;1)=log(3/2)-log(3)=-log(2).
    return dict(beta=list(map(str,v)),log=list(map(str,y)))
if __name__=='__main__':
    q=check()
    print(q)
    (results/'v20r00_lastcheck.json').write_text(json.dumps(q,indent=1)+'\n',encoding='utf8')
