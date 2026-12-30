"""Independent reduction of the cut 1 sphere, including (omega-w)^v as a polynomial."""
from v20rfourp_spin import *
from v20rvjet_can import xp,kron
from v20rvjet_period import push
def provider1(j):
    P,Q=spin.res0(j)
    h=P.rows;I=s.eye(6*h)
    E=[kron(M,s.eye(h))for M in xp(True)]
    E[0]+=2*I;E[1]+=5*I;E[2]+=I+kron(s.eye(6),P)
    E[3]+=I*(1+3*int(j!=0))+kron(s.eye(6),Q)
    E[4]-=8*I
    U=tuple(E[2:]);T=push(U,(s.diag(E[0],E[0]),s.diag(E[1],E[1])))
    H=reg(gamma(((1,2),(1,-1)),((1,1),))[1])
    # Regularized t=0 value F_* = 2 - Gamma(1+2b)Gamma(1-b)/Gamma(1+b).
    W=spin.spin_start(j);M=s.Matrix([1,1,2,0,0,0]);Y=s.Matrix([0,0,1,0,0,0])
    ini=[kron(M,W[n])-kron(Y,sum((H[k]*W[n-k]for k in range(n+1)),s.zeros(h,1)))for n in range(7)]
    return U,T,ini
def convolution1(c,j):
    n,G=norm();d=spin.res0(j)[0].rows
    out={}
    for (p,x,y,v,f,q,g,nu,eta,A),z in read(1,c,j).items():
        assert v>=0
        h,H,e,B=cached_lambda(1,nu,eta,A,g)
        T=combine(G,H)
        for l0 in range(v+1):
            a,L=shifted(j,f,q,x+l0,y,g)
            m=power_series(n*z*h,4+a-e)*(sign(l0)*comb(v,l0))
            p0=add(p,(0,l0-v,0,0,v-l0))
            for q0,l,t in L:
                v0=m*t
                if not v0.length():continue
                h0=add(p0,q0)
                for w,k,r0 in B:
                    addterm(out,(add(h0,w),k*d+l,T),v0*r0)
    return {k:v for k,v in out.items()if v.length()}
def main():
    guard(900)
    source=json.loads(target.read_text(encoding='utf8'))
    expected={(t['color'],t['j']):t['b']for t in source['by_chart']if t['i']==1}
    rows=[];st=time.monotonic()
    for j in (1,2,0):
        U,T,ini=provider1(j)
        K=moments(*T,moments(U[0],U[1],ini))
        eu=Extended(U,T)
        print('initial',j,round(time.monotonic()-st,2),flush=True)
        for c in colors:
            L=convolution1(c,j);R0=reduce2(eu,L);z=contribution(K,R0)
            diff=[s.expand(z[k]-s.sympify(expected[c,j][str(k)]))for k in z]
            print(j,c,len(L),len(R0),diff,round(time.monotonic()-st,2),flush=True)
            assert not any(diff)
            rows.append(dict(j=j,color=c,monomials=len(L),exact=True))
        eu.coeff.cache_clear();eu.one.cache_clear();eu.reduce.cache_clear()
    save(results/'v20rfourp_spinone.json',dict(input_sha256=digest(srcfile),reference_sha256=digest(target),
        method='cut 1, Laplacian and w integration by parts, independent angular moments in {0,1}',
        powers=list(range(-6,1)),by_chart=rows))
if __name__=='__main__':main()
