"""Independent angular quadrature against the original sphere and MCFM amplitudes."""
from v20cmab_real import *
from v20cmab_moment import check as check_jets
from v20ab_kernel import op
from v20ab_pp import fixed,borntrace
from abrr_virt_mp import phase,amplitude,mp
from scipy.special import roots_legendre
from unittest.mock import patch

def single(grid,values):
    n=len(values)
    bits=tuple(int(a>.5)for a in values)
    scale=[(v/(1-v)if b else (1-v)/v)-1 for b,v in zip(bits,values)]
    z=(bits,standard(n),(),{k:(0,)*n for k in ('g','t','s','u','a','b','A','B','X','Y','S','G','R','Z','S3','S4','S6','L23','L24','L26','L27','L53','L54','J34','J36','J3141','J4161')})
    G=Grid(z,1,scale)
    return G
def direct(g,r,t,l):
    d=1-g;u=t*t*g;S=(1-t)*(1-g*t)
    a=t*(g+d*r);b=t*(1-d*r)
    A=a-u;B=b-u;X=1-b;Y=1-a
    delta=a*b-u;v=t*d/2;E=t*(1+g)/2
    h=1-l;z=S/(X*Y)
    out=[]
    with mp.workdps(52):
        raw=[[float(v)for v in row]for row in op(*map(mp.mpf,(S,A,B,u,l)),mp.sqrt,mp.log)]
        for pg in [False,True]:
            K=fixed(*map(mp.mpf,(X,Y,z,h)),pg,mp.sqrt,mp.log)[0]
            if not pg:K-=8*l*borntrace(a,b,u,S)*mp.log(S*u/(A*B))/u
            out.append(float(K*(2 if pg else 1)*t**3*d*d*S*delta/(8*X*Y*l*h)))
        # MCFM angular fit on the real quadratic form at four generic directions.
        W=[];L=[]
        for mu,ph in [(.46,.79),(-.23,2.31),(.11,1.48),(.83,.29)]:
            n=np.sqrt(1-mu*mu)*np.cos(ph)
            L.append([1,n*n,mu*mu,n*mu])
            W.append(float(amplitude(phase(S,u,1-2*r,mu,ph))[1]*u/16))
        co=np.linalg.solve(L,W)
    q,w=roots_legendre(112)
    q=q[:,None];w=w[:,None]/16
    phi=np.arange(8)[None,:]*np.pi/4+.07
    p=np.sqrt(1-q*q)*np.cos(phi)
    normal=np.sqrt(1-q*q)*np.sin(phi)
    # Compute D_i from the four momenta, without the scalar projection.
    c=1-2*r;st=np.sqrt(1-c*c)
    D1=X*v*q-np.sqrt(S*u)*st*p-((1-E)*c-v)*E*q
    D2=2*v*q-D1
    ct=3*u*(1-u/((E+v*q)*(E-v*q)))
    def pair(a,Q,C):
        m=(a+C)/2;n=(a-C)/2
        return 3*m*(1-m/(Q*(E+v*q)))+3*n*(1-n/(Q*(E-v*q)))
    ca=pair(A,X,D1)
    def ev(c):
        return c[0]+(c[1]*D1**2+c[2]*D1*D2+c[3]*D2**2)/(4*u)+S*c[4]*normal**2
    out.extend((np.sum(w*ev(raw[0])*ca),np.sum(w*ev(raw[1])*ct)))
    HV=co[0]+co[1]*p*p+co[2]*q*q+co[3]*p*q
    out.extend(v0*t*d*d/g for v0 in (np.sum(w*HV*3*S*(1-S/(X*Y))),np.sum(w*HV*ca*2),np.sum(w*HV*ct)))
    return np.array(out)
def fast(g,r,t,l):
    G=single(None,(g,r,t,l));H=single(None,(g,r,t))
    def identity(G,f,*a):return f.c[()].item()
    with patch('v20cmab_real.integrate',identity):
        P=primary(G)
    q,s=tensors(G,'q')
    p,_=tensors(G,'g')
    with patch('v20cmab_spin.integrate',identity):
        h=virtual(H)
    return np.array(P+[(p+q).c[()].item(),s.c[()].item()]+h)
def main():
    check_jets()
    rows=[]
    for z in [(.31,.47,.72,.49),(.72,.85,.22,.68),(.042,.25,.94,.086),(.15,.93,.33,.86),(.66,.32,.82,.24)]:
        a=direct(*z);b=fast(*z)
        err=abs(a-b)/(1+abs(a))
        print(z,err,flush=True)
        rows.append(dict(point=z,raw=a.tolist(),projected=b.tolist(),scaled=err.tolist()))
        assert max(err)<1e-9,(a,b)
    (ROOT/'results/v20cmab_anglecheck.json').write_text(json.dumps(dict(columns=['PP','PG','mixed','same','H_PP','H_PS','H_SS'],rows=rows),indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()



