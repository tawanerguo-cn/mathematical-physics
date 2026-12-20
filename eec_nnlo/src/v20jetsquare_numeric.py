"""Numerical Mellin integration, independent of the iterated-integral transport.
Both checks share the reduced canonical differential equations.
"""
import json
from collections import defaultdict
from time import perf_counter
from flint import acb as C,acb_mat as Mat,arb,ctx,fmpq as Q
from v20jetsquare_reduce import t_matrices,y_matrices,results,sy
from v20jetone_numeric import Id,rb,half

def frobenius(b,ABC,init,rho,N):
    # Here y runs backwards from y=1. This implements the two-sided
    # Frobenius/Mellin integration also used in v20jetone_numeric.
    A,B,Q=[Mat([[int(t)for t in row]for row in M.tolist()])for M in ABC]
    v=Mat([[i] for i in init]);d=len(init);I=Id(d);zero=Mat(d,1)
    R1=zero;R2=zero;val=zero
    M=3*B+2*A+Q;T=A+B+Q
    s=rho*b;u=zero;w=v*half**s;h=rb(s,N)
    for n in range(N):
        val+=w;R1-=w/(s+n);R2+=w*h[n]
        z=s+n
        vec=((3*I*z-M*b)*w-(I*(z-1)-T*b)*u/2)/2
        u,w=w,((I*(z+1)-B*b).solve(vec)/2).mid()
    L=zero;Q1=zero
    for n in reversed(range(1,N+1)):
        term=val*half**n-(Q-B)*L*b+(I*n+T*b)*Q1
        L,Q1=(I*n+A*b).solve(term).mid(),L
    J1=(R1-L-Q1)*b
    J2=(R2+L-Q1)*b
    J0=A.solve(-(B*J1+Q*J2))
    return [J0,J1,J2]

def functions(b,N):
    out={}
    for a,init in [(7,[1,1]),(13,[1,0,1,0])]:
        x,y=t_matrices(a)
        out[a]=-frobenius(b,[y,x,sy.zeros(len(init))],init,1,N)[1]
    out[0]=frobenius(b,y_matrices()[1],[1,0,-1,0,0,0,0,0],2,N)
    return out

def factor(a,b):
    def gamma(n):return (1+n*b).gamma()
    common=4*(-3*arb.const_euler()*b).exp()*gamma(6)/(3*b**4*(1+b)*gamma(8))
    if a==7:return common*gamma(4)**2/((1+8*b)*gamma(1)*gamma(8))
    return common*gamma(4)*gamma(-2)/((1+2*b)*gamma(3))

def run(n=20,r='.004',N=100):
    tic=perf_counter();ctx.prec=245
    D=json.loads((results/'v20jetsquare_rows.json').read_text(encoding='utf8'))
    ref=json.loads((results/'v20jetsquare_answer.json').read_text(encoding='utf8'))
    ans=defaultdict(lambda:[0]*6)
    for j in range(n//2+1):
        b=C(r)*(C(0,2*j)*C.pi()/n).exp() if j not in (0,n//2)else C(r)*(1 if j==0 else -1)
        funcs=functions(b,N)
        pts=defaultdict(lambda:C(0))
        for i,c,l,h,k,poly in D['rows']:
            a=D['audit'][str(i)]['I'][0];u=C(0)
            for t in reversed(poly):u=u*b+C(Q(t))
            pts[i,c]+=u*funcs[a][l,0]*(1 if a==13 else funcs[0][h][k,0])
        for key,val in pts.items():
            z=val*factor(D['audit'][str(key[0])]['I'][0],b)
            assert z.is_finite()
            for k in range(6):ans[key][k]+=(z*b**(4-k)).real*(1 if j in (0,n//2)else 2)/n
    errors=[]
    for (i,c),row in ans.items():
        for k,x in enumerate(row):
            y=C(ref['by_group_numeric'][str(i)][str(c)][k])
            errors.append((float(abs(x-y)/(1+abs(y))),i,c,k-4))
    print('Mellin check',sorted(errors,reverse=True)[:5],round(perf_counter()-tic,3))
    obj=dict(scope='Taylor-regular IBP shared. Independent Frobenius/Mellin evaluation of the two canonical systems.',
             n=n,r=r,N=N,worst=sorted(errors,reverse=True)[:8],
             terms=[[i,c,[x.mid().str(28,radius=False)for x in row]]for (i,c),row in sorted(ans.items())])
    (results/'v20jetsquare_numeric.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
