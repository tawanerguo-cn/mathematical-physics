"""Delta derivative of the measurement exponent at the triple and quadruple poles."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrrone_gamma import *
import v20backrad_three as raw
from v20backrad_ib import reduce,polyXY,table,compact

def derived(u,order,mirror=False):
    out=defaultdict(lambda:P([]))
    center=defaultdict(lambda:P([]))
    for i,R,F,w in raw.candidates(cutoff=order,unsat=u,mirror=mirror):
        src=defaultdict(lambda:P([]))
        for col,j,h,x0,y0 in R:src[h,col]+=P([0]*j+[Q(x0,y0)])
        weights=defaultdict(list)
        for (m,col),q in src.items():weights[m].append((col,q))
        for m,v,r0 in w:
            rem=list(r0);power=rem[u];rem[u]=0;rem=tuple(rem)
            rr=raw.diff(raw.r,raw.x(3))if u==3 else raw.r
            V={((0,)*4,raw.scaled(rr,-power)):(one,ZERO)}
            U=Counter({mask(*e):l for e,l in zip(E,v)if l})
            U.subtract(F);U.update({32:-order-1,33:-order-1})
            for I,k in U.items():
                if not k:continue
                T=raw.parts(u,I,k,rem,order)
                W=defaultdict(lambda:(ZERO,ZERO))
                for (d,h),(l,dl)in V.items():
                    for (e,m0),n in T.items():
                        D=raw.plus(d,e)
                        if raw.fits(D,rem):
                            key=D,raw.plus(h,m0);P0,P1=W[key]
                            W[key]=P0+l*n,P1+dl*n+(l*n.derivative()*b/2 if I>=32 else ZERO)
                V=W
            for (d,h),(l,dl)in V.items():
                if d!=rem:continue
                for col,q in weights[m]:
                    out[col,h]+=q*dl
                    center[col,h]+=q*l
    assert {key:t for key,t in center.items()if t}=={(c,h):t for c,h,t in table(u,order,mirror)}
    return [(i,h,v)for (i,h),v in out.items()if v]

def compress(u,A):
    S=defaultdict(lambda:P([]))
    for i,h,q in A:
        x,y,z,l,t,j,r,p,a,c=h
        if u==2:x,y,z,l,t,j=y,z,x,j,l,t
        assert t+j<=1
        m=x+y+l+a+c
        for (xx,yy),w in polyXY(l,t,j).items():
            for dm,dz,sgn in ([(0,0,1),(0,1,-1),(1,0,-1)]if t+j else [(0,0,1)]):
                if z+dz>=0 and u!=3:continue
                for tag,d in reduce(x+xx,y+yy,r,p,a,c).items():
                    S[i,z+dz,m+dm,*tag]+=q*(w*sgn*d)
    return {h:t for h,t in S.items()if t}

def prepare(mirror=False):
    D={}
    for k in (2,3):
        for u in (0,3,1,2):
            A=derived(u,k,mirror)
            W=compress(u,A)
            D[u,k]=W
            print('delta',mirror,u,k,len(A),len(W),flush=True)
    return D

@cache
def beta_deriv(j,p):
    # b B(j+sigma*b,-j-p+(2+tau-sigma)b) at tau^1, return sigma^0 and sigma^-1
    n=-j-p
    diff=high.logder(n,2)-high.logder(-p,2)
    T=beta(j,p)
    second=log_slope(n,2)+(Q(1,4)if n<=0 else 0)
    return jet(at(T,0)*diff-at(T,-1)*second),jet(at(T,-1)*diff)

@cache
def quadruple():
    # Replacing (1+V)(1+U) by Sigma changes the NLP only linearly in delta.
    from v20backrad import candidates,pieces
    out=[P([])for _ in range(7)]
    for i,R,F,w in candidates():
        src=defaultdict(list)
        for c,j,t,n,d in R:src[t].append((c,Q(n,d)*b**j))
        for t,v,r in w:
            rem=sum(k<<l for l,k in enumerate(r))
            for d,n in pieces(F,v,rem,2).items():
                if max(d[:3])<0 and d[-1]>=2:
                    tensor=1-2*b if d[:3]==(-1,-2,-1)else one
                    for c,q in src[t]:
                        out[c]+=q*n*tensor*comb(d[-1],2)*b**d[-1]/12
    return out

def evaluate(D):
    beta_deriv.cache_clear()
    S=defaultdict(lambda:P([]))
    for (u,k),T in D.items():
        for (col,z,m,tag,x,y,r,p),q in T.items():
            g,d=high.outer(z,m)
            f,a=high.inner(tag,x,y,r,p,u in (0,3))
            S[k,col]+=jet(q*(g*f+(d*a if u==3 else 0)))
        if u in (0,3):
            for (col,z,m,tag,x,y,r,p),q in compact(u,k).items():
                assert tag=='G'
                g,d=high.outer(z,m)
                f,a=beta_deriv(r,p)
                S[k,col]+=jet(q*high.innerG(-x,-y)*(g*f+(d*a if u==3 else 0)))
    J=high.gprod(2,[(0,1)]*3+[(1,-2)],[(0,3)])
    for c,w in enumerate(quadruple()):S[2,c]+=jet(w*J)
    return S

if __name__=='__main__':
    expand('delta',evaluate,prepare())
