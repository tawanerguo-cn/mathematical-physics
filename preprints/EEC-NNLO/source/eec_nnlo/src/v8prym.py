"""Exchange order of two residues and project the elliptic kernel onto its genus-two summand."""
from v8period import load,colors,su3,Full,sample,root,json
from v8trace import v,t,X,I,Q,P,embed,extract,system,canonical,log,array
from v8hermite import pol,add,diffY,pack
def prym():
    shape=sample()
    T=Full(shape);f=T.f
    ft=f.derivative(2)
    _,D1,D2,D3=system(shape)
    G=embed(D1*D2);F=T.curve
    B,M=load()
    d=B/(f**2)
    assert d*f**2==B and not ft.derivative(2)
    Aref=json.loads((root/'results/v8trace.json').read_text())['colors']
    Href=json.loads((root/'results/v8hermite.json').read_text())
    d0=d%f;dt=d.derivative(2)%f
    def Tr(n,h):
        den=h%f
        dc=T.conj(den,0)
        a=((n%f)*dc)%f
        return canonical(extract(a+T.conj(a,0)),extract((den*dc)%f))
    def check(A,c):
        u=A%f;w=A.derivative(2)%f
        n=((w*d0-u*dt)*2*G-u*d0*G.derivative(2))%f
        pr=Tr(n,2*G*d0**2*ft) # -Tr f_v*C/p', p'=-f_v/f_t
        jump=Tr(-u,d0*ft)
        exact=diffY(canonical(jump[0],jump[1]*F),F)
        R=add(pr,exact)
        if c!='SU3':assert R==tuple(map(pol,Aref[c]['R']))
        a=pack(*pr,F)
        assert a['compact']==Href[c]['compact'] and a['infinity']==Href[c]['infinity'] and sorted(a['poles'])==sorted(Href[c]['poles'])
        log(c,pr[0].degree(),pr[1].degree(),a['finite_pole_pairs'])
        return dict(projected=list(map(array,pr)),jump=list(map(array,jump)),
            verified=['R=P+(d-Fprime/(2F))J','all compact modes and all residues unchanged'])
    out={c:check(A,c) for c,A in M.items()}
    out['SU3']=check(sum(M[c]*q for c,q in su3().items()),'SU3')
    return out
if __name__=='__main__':
    (root/'results/v8prym.json').write_text(json.dumps(prym(),indent=1)+'\n')
