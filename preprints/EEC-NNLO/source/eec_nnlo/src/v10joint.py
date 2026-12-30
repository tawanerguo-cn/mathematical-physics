"""Commuting double-soft and triple-collinear limits before averaging."""
from v9factor import *
def lead(f):
    # x0=1-r^2, x1=r^2 y, x2=r^2(1-y). invariant c=r^2 d. x now means r
    n=f.compose(x*u,x*v,a,b,x*x*c,1-x*x,x*x*y,H,J,K,e)
    if not n:return 0,O
    j=min(q[5] for q,w in n.terms())
    return int(j),T.from_dict({q[:5]+(0,)+q[6:]:w for q,w in n.terms() if q[5]==j})
def models():
    S=a+b;X=y*(1-y);W=a*(1-y)+b*y
    d=2*a*b*X*c*c*S*S
    independent=4*c*c*S*S
    K0=S*c-(a-S*y)**2
    L0=(2*S-W)*(W-c)*c*S+2*a*b*X*((1-e)*(a-S*y)**2-2*c*S)
    D0=4*a*b*X*K0
    return d,dict(FFF=(independent,O),FFA=(L0,O),FAA=(O,independent+L0),FFf=(D0,O),FAf=(O,D0),S=(O,O))
def check():
    raw=json.loads((root/'results/v9triple.json').read_text())
    den,A=models();out={}
    for k,w in raw.items():
        p,d=map(read,w['raw'])
        n,t=lead(p);j,z=lead(d)
        q,g=A[k]
        assert not t or j-n==4
        assert not t.derivative(0) and not t.derivative(1)
        l=3*H*J*K*den*t;r=z*(q*(hard(H,J,K)+hard(J,H,K))+g*hard(K,H,J))
        log(k,n,j,len(l),len(r),l==r)
        assert l==r
        out[k]=dict(n=n,j=j,terms=len(l),equal=l==r)
    return out
if __name__=='__main__':
    (root/'results/v10joint.json').write_text(json.dumps(check(),indent=1)+'\n')
