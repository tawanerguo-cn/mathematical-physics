"""Independent physical CDR spin sums and EERAD3 antenna algebra checks."""
from functools import lru_cache
import numpy as np
from singlet_born import matrices,sample
from v4b_tree import rows,raw,at,ROOT,pairs,F,poly,relabel
from math import prod
import json

def spins(p,G):
    metric=np.r_[1,-np.ones(len(G)-1)]
    def spin(v):
        # Factor P.gamma gamma^0 as B B^dagger for all positive-energy legs.
        M=np.einsum('a,aij->ij',metric*v,G)@G[0]
        w,V=np.linalg.eigh(M)
        B=V[:,len(w)//2:]*np.sqrt(w[len(w)//2:])
        assert np.linalg.norm(B@B.conj().T-M)<1.e-12
        return B
    return [spin(v) for v in p]

def matrix(p,D,J=None):
    G=matrices(D);n=len(G[0])//4
    p=np.pad(p,[(0,0),(0,D-4)])
    eta=np.r_[1,-np.ones(D-1)]
    a,b,k,l=p
    def dot(x,y):return (x*eta)@y
    s=tuple(2*dot(p[i],p[j]) for i,j in pairs)
    def den(q):
        m=dot(q,q)
        return 1/m if J is None else sum((1-m)**j for j in range(J))
    def gamma(x):return np.einsum('a,aij->ij',x*eta,G)
    def P(x):return gamma(x)*den(x)
    def basis(x):
        E=np.linalg.qr(x[1:,None],mode='complete')[0]
        return np.pad(E[:,1:].T,[(0,0),(1,0)])
    def left(M):return M.conj().T@G[0]
    U=spins(p,G)
    A=left(U[0]);B=U[1]
    R=P(a+k+l);T=P(-b-k-l)
    def current(H,v):return A@(gamma(v)@R@H+H@T@gamma(v))@B
    def order(H,x,y,r,t):
        F=gamma(x);L=gamma(y)
        L1=P(a+r);L2=P(-b-t)
        return A@(F@L1@L@R@H+F@L1@H@L2@L+H@T@F@L2@L)@B
    def pair(H,i,j,r,t):
        a,b,c,d=p[[i,j,r,t]]
        u=left(U[i])@(G@P(a+c+d)@H+H@P(-b-c-d)@G)@U[j]
        v=left(U[r])@G@U[t]
        return den(c+d)*np.einsum('mab,mcd,m->abcd',u,v,eta).transpose(np.argsort([i,j,r,t]))
    def inner(X,Y):return np.vdot(X,Y).real
    FF=FA=direct=X=ghost=0.
    # use covariant contraction for the polynomial regulator only
    def pol(x):
        return zip(-eta,np.eye(D)) if J is not None else ((1,v) for v in basis(x))
    for w,H in zip(-eta if J is not None else np.ones(D-1),G if J is not None else G[1:]):
        for wx,x in pol(k):
            for wy,y in pol(l):
                V=(k-l)*dot(x,y)+dot(k+2*l,x)*y-dot(2*k+l,y)*x
                vertex=den(k+l)*current(H,V)
                M=order(H,x,y,k,l)-vertex
                N=order(H,y,x,l,k)+vertex
                FF+=w*wx*wy*inner(M+N,M+N)/(32*n)
                FA-=w*wx*wy*inner(M,N)/(32*n)
        if J is not None:ghost+=2*w*inner(current(H,k),current(H,l))*den(k+l)**2/(32*n)
        m=pair(H,0,1,2,3)
        r=m+pair(H,2,3,0,1)
        t=pair(H,0,3,2,1)+pair(H,2,1,0,3)
        direct+=w*inner(m,m)/(16*n**2)
        X-=w*inner(r,t)/(32*n)
    return s,(FF,FA+ghost,direct,X)

@lru_cache(None)
def antenna():
    import ast
    from amplitude_antenna import read_member
    lines=read_member('src/core/ants.f').decode().splitlines()
    blocks={}
    for name,start,end in [('A40',793,841),('A40tilde',857,912),('B40',924,946)]:
        eq=[]
        for line in lines[start-1:end]:
            if not line.strip() or line[0]!=' ':continue
            if line[5]==' ':eq.append(line[6:].strip())
            else:eq[-1]+=line[6:].strip()
        code=ast.parse('\n'.join(eq).replace('d0',''))
        for node in ast.walk(code):
            assert isinstance(node,(ast.Module,ast.Assign,ast.Name,ast.Load,ast.Store,ast.BinOp,ast.UnaryOp,ast.UAdd,ast.USub,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow,ast.Constant)),node
            if isinstance(node,ast.Constant):assert type(node.value)==int
        blocks[name]=compile(code,'ants.f','exec')
    return blocks

def ref(S):
    def calc(S,n):
        env={'s'+str(i+1)+str(j+1):x for (i,j),x in zip(pairs,S)}
        exec(antenna()[n],{'__builtins__':{}},env)
        return env[n]
    from exch_kernel import c40
    A=calc(S,'A40')+calc(relabel(S,(0,1,3,2)),'A40')
    T=calc(S,'A40tilde');B=calc(S,'B40')
    return T,A,B,c40(*S)

def symbolic():
    from sympy.polys.fields import field
    from sympy import QQ
    R,*S=field('a,b,c,d,e,f',QQ)
    G={m:sum(v for (i,j),v in zip(pairs,S) if m>>i&1 and m>>j&1) for m in range(3,15)}
    w=[R.zero for i in range(5)]
    for i,d,n,P in rows():
        V=sum((int(c.p)*prod(x**int(r) for x,r in zip(S,m) if r)/int(c.q)) for m,c in P.terms())
        w[i]+=V*4**n/prod(G[m] for m in d)
    T,A,B,X=ref(S)
    for i,r in enumerate((w[0]-T/2,w[1]+w[2]-(A-T)/4,w[3]-B,w[4]-2*X)):
        assert not r,(i,str(r)[:120])
    return True

def check():
    maxerr={}
    for D in (4,6,8,10):
        for J in (None,1,2):
            err=np.zeros(4)
            for seed in ([7,29,88] if D<=6 else [29]):
                s,z=matrix(sample(seed),D,J)
                ref=np.array(z);value=np.array(raw(s,D,J))
                err=np.maximum(err,abs(ref-value)/(1+abs(ref)))
            assert err.max()<1e-10,(D,J,err)
            maxerr[f'D={D},J={J}']=err.tolist()
    return maxerr
if __name__=='__main__':
    out=dict(scaled_error_ggFF_ggFA_direct_exchange=check(),exact_D4_identity=symbolic())
    print(out)
    (ROOT/'results/v4b_check.json').write_text(json.dumps(out,indent=2)+'\n')
