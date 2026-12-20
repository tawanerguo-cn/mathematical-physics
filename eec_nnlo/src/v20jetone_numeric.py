"""Frobenius + Mellin integration check, independent of the Euler-period reduction."""
from v20jetone import systems,results,sy
from flint import acb as C,acb_mat as Mat,arb,ctx
from collections import defaultdict
from functools import lru_cache
from time import perf_counter
import json
half=C(1)/2

def B(a,b):return a.gamma()*b.gamma()*(a+b).rgamma()
@lru_cache(None)
def Id(n):return Mat([[int(j==k)for j in range(n)]for k in range(n)])
@lru_cache(None)
def matrices(arg):
    return [Mat([[int(t)for t in row]for row in M.tolist()])for M in systems(arg)[1]]

def bottom(b,t,N):
    # g = b int_0^1 lambda^{b-1}(1-lambda)^{(2+t)b} F(1-b,b;1+b;lambda) d lambda
    # At 0 integrate the two-component system coefficientwise.
    u=v=half**b
    f=v
    for n in range(1,N):
        x=n-1+b
        u=half*u*(x-(4+t)*b)/n
        v=(half*v*(x-(2+t)*b)+b*u)/(n+b)
        f+=b*v/(n+b)
    # Gauss connection at 1; multiply the nontrivial series by (1-r)^(b-1).
    K=Mat([[0,1],[0,-b]])
    L=Mat([[0,0],[-2*b,-b-1]])+Id(2)*(b-1)
    A=b*B(b,b)
    g0=half**((2+t)*b+1)
    g1=Mat([[half**((3+t)*b+1)],[0]])
    for n in range(N):
        f+=b*(A*g0/(n+1+(2+t)*b)-g1[0,0]/(n+1+(3+t)*b))
        g0*=half
        g1=(Id(2)*(n+1)-K).solve((Id(2)*n-K-L)*g1).mid()/2
    m=b*B(2*b,1+(2+t)*b)
    v=b*B(b,1+(3+t)*b)
    return [m,v,f,-m*2/(2+t),-v/(3+t),-v*(4+t)/((3+t)*(2+t))]+[C(0)]*6

def initial(arg,base,more,coeff):
    if arg<0:return [(4,Mat([[x]for x in base]))]
    active=arg in (1,3)
    ans=[z for j in range(4)for k in (1,4 if active else 1)for z in [v*k for v in base[3*j:3*j+3]]]
    out=[(4,Mat([[x]for x in ans]))]
    if active:
        vec=base if arg==1 else more
        W=[z for j in range(4)for z in [C(0)]*3+[v*coeff for v in vec[3*j:3*j+3]]]
        out.append((6,Mat([[x]for x in W])))
    return out

def rb(s,N):
    y=C(0);out={}
    for n in reversed(range(N+24)):
        y=1/(4*(n+s+1))+y/4
        out[n]=y
    return out

def frobenius(b,arg,init,N):
    A,B0,Q=matrices(arg)
    d=A.nrows();I=Id(d);zero=Mat(d,1)
    R1=zero;R2=zero;val=zero
    M=3*B0+2*A+Q
    T=A+B0+Q
    for rho,v in init:
        s=rho*b
        u=zero;w=v*half**s
        h=rb(s,N)
        for n in range(N):
            val+=w
            R1-=w/(s+n)
            R2+=w*h[n]
            z=s+n
            vec=((3*I*z-M*b)*w-(I*(z-1)-T*b)*u/2)/2
            u,w=w,((I*(z+1)-B0*b).solve(vec)/2).mid()
    # Left integrals J_n = int_0^.5 y^(n-1)/(1-y^2) F(y) dy
    L=zero;Q1=zero
    for n in reversed(range(1,N+1)):
        term=val*half**n-(Q-B0)*L*b+(I*n+T*b)*Q1
        L,Q1=(I*n+A*b).solve(term).mid(),L
    J1=(R1-L-Q1)*b
    J2=(R2+L-Q1)*b
    J0=A.solve(-(B0*J1+Q*J2))
    return [J0,J1,J2]

def number(q):
    from flint import fmpq
    return C(fmpq(q))

def trial(b,N,rows):
    left=bottom(b,0,N);right=bottom(b,2,N)
    coeff=-3*(1+8*b).gamma()*(1-2*b).gamma()*(1+6*b).rgamma()
    R={a:frobenius(b,a,initial(a,left,right,coeff),N)for a in set(q[2]for q in rows)}
    out=defaultdict(lambda:C(0))
    norm=2*(-3*arb.const_euler()*b).exp()*(1-2*b).gamma()*(1+2*b).gamma()**2*(1+6*b).gamma()*(1+3*b).rgamma()*(1+8*b).rgamma()/(b**5*(1+b)**2)
    bub=2*(1+b).gamma()**2*(1+2*b).rgamma()
    for i,c,a,j,k,W in rows:
        p=C(0)
        for u in reversed(W):p=p*b+number(u)
        out[i,c]+=p*R[a][j][k,0]*(1 if k%3 else bub)
    return {k:v*norm for k,v in out.items()}

def run(n=20,r='.004',N=96):
    tic=perf_counter();ctx.prec=240
    rows=json.loads((results/'v20jetone_rows.json').read_text(encoding='utf8'))['rows']
    ans=defaultdict(lambda:[0]*7)
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp() if j not in (0,n//2)else C(r)*(1 if j==0 else -1)
        v=trial(b,N,rows)
        for key,value in v.items():
            assert value.is_finite()
            for k in range(7):ans[key][k]+=(value*b**(5-k)).real*(1 if j in (0,n//2)else 2)/n
        print('circle',j,round(perf_counter()-tic,2),flush=True)
    ref=json.loads((results/'v20jetone_answer.json').read_text(encoding='utf8'))
    errs=[]
    for (i,c),row in ans.items():
        for k,x in enumerate(row):
            y=C(ref['by_group_numeric'][str(i)][str(c)][k])
            errs.append((float(abs(x-y)/(1+abs(y))),i,c,k-5))
    print('largest errors',sorted(errs,reverse=True)[:8])
    obj=dict(scope='Euler-period expressions versus direct Frobenius integration of the reduced simplex, shared Taylor-regular IBP.',
             n=n,r=r,N=N,worst=sorted(errs,reverse=True)[:8],
             terms=[[i,c,[x.mid().str(28,radius=False)for x in row]]for (i,c),row in sorted(ans.items())])
    (results/'v20jetone_numeric.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
