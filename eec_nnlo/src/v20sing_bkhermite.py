"""Final Hermite reduction on y^2=q(k), with a half-integer exponent
only in the second quadratic trace. Verify the matrix identities exactly."""
from v20sing_bsolve import *
from flint import fmpq_mat as Mat
from collections import defaultdict

def exact(p,d):
    a,r=divmod(p,d)
    assert not r
    return a
def reduced(a,d):
    h=a.gcd(d)
    return exact(a,h),exact(d,h)
def lcm(P,F):return P*exact(F,P.gcd(F))

def final_reduce(idx,z):
    table=load('bk'+str(idx));states=table['states']
    grades=list(map(wgt,states))
    gg=list(map(gauge,states))
    S=Poly([0,z,-z]);T=Poly([1,-z])
    M=S*T
    weights={}
    for i,a,b in table['weights']:
        f,h=to_poly([a,b],z)
        if gg[i]:f,h=reduced(f*T,h*S)
        weights[i]=f,h;M=lcm(M,h)
    links=[]
    pool=[to_poly(row,z)for row in table['pool']]
    for i,row in enumerate(table['matrix']):
        out=[]
        for j,r in row:
            a,b=pool[r]
            if i==j:
                assert gg[i]in (2,3)
                assert 2*S*T*a+gg[i]*(S.derivative()*T-S*T.derivative())*b==0
                continue
            if bool(gg[i])!=bool(gg[j]):
                if gg[i]:a,b=reduced(a*S,b*T)
                else:a,b=reduced(a*T,b*S)
            assert grades[j]==grades[i]-1
            assert b.gcd(b.derivative()).is_constant() and a.degree()<b.degree()
            M=lcm(M,b);out.append((j,a,b))
        links.append(out)
    L=M.gcd(M.derivative());D=exact(M,L)
    assert D.gcd(D.derivative()).is_constant()
    R=exact(D*L.derivative(),L)
    Rq=(exact(D*S.derivative(),S)-exact(D*T.derivative(),T))/2
    N=defaultdict(Poly,{i:a*exact(M,b)for i,(a,b)in weights.items()})
    h,l=D.degree(),L.degree();m=max(h+l,max(p.degree() for p in N.values()))
    ps=Poly([0,1])
    @lru_cache(None)
    def make(odd):
        A=R+(Rq if odd else Poly())
        deg=[j for j in range(m-h+2) if odd or j!=l]
        basis=[D*(ps**j).derivative()-A*ps**j for j in deg]+[L*ps**j for j in range(h-int(odd))]
        B=Mat([[c[i]for c in basis]for i in range(m+1)])
        Y=B.inv()
        assert Y*B==Mat([[int(i==j)for j in range(m+1)]for i in range(m+1)])
        return Y,deg,A
    rows=[]
    for w in range(max(grades),-1,-1):
        for odd in (False,True):
            sel=[i for i in list(N) if N[i] and grades[i]==w and odd==(gg[i]==3)]
            if not sel:continue
            B,deg,A=make(odd)
            for start in range(0,len(sel),64):
                block=sel[start:start+64]
                X0=B*Mat([[N[i][j] for i in block] for j in range(m+1)])
                for col,i in enumerate(block):
                    P0=Poly()
                    for r,t0 in enumerate(deg):P0[t0]=X0[r,col]
                    V=Poly([X0[j+len(deg),col]for j in range(h-int(odd))])
                    assert N[i]==D*P0.derivative()-A*P0+L*V
                    for j,f,b in links[i]:
                        N[j]-=P0*f*exact(D,b)
                    rows.append([i,list(map(str,P0.coeffs())),list(map(str,V.coeffs()))])
    return dict(z=str(z),part=idx,size=m+1,D=list(map(str,D.coeffs())),L=list(map(str,L.coeffs())),
                elliptic_weights=[i for i,a,r in rows if gg[i]==3 and r],coefficients=len(rows),rows=rows)
if __name__=='__main__':
    results=[]
    for z in [Q(1,2),Q(37,100)]:
        for idx in (0,1):
            start=time.perf_counter()
            d=final_reduce(idx,z)
            if z==Q(1,2):save('bkr'+str(idx),d)
            del d['rows']
            d['seconds']=time.perf_counter()-start
            print(idx,z,d['size'],d['coefficients'],d['elliptic_weights'],d['seconds'],flush=True)
            results.append(d)
    (root/'results/v20sing_Bqq_hermite.json').write_text(json.dumps(results,indent=1)+chr(10),encoding='utf-8')
