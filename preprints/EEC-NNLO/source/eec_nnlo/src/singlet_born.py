"""Different-current interference of tree qqbar QQbar. See derivations/singlet_born.md."""
import itertools

def wick(T):
    if not T:
        yield 1,()
    for j in range(1,len(T)):
        for sign,terms in wick(T[1:j]+T[j+1:]):
            yield sign*(-1)**(j-1),((T[0],T[j]),)+terms

def derive():
    import sympy as s
    a,b,c,d,e,f=s.symbols('a b c d e f')
    D=s.symbols('D')
    pairs=dict(zip(itertools.combinations(range(1,5),2), (a,b,c,d,e,f)))
    def dot(r,l):
        R={'X':(1,3,4),'Y':(1,2,3)}
        return sum(pairs[tuple(sorted([i,j]))] for i in R.get(r,[r]) for j in R.get(l,[l]) if i!=j)
    def reduce(graph):
        prod=1
        graph=list(graph)
        for node in 'uvm':
            if not any(node in p for p in graph):continue
            x,y=[p for p in graph if node in p]
            left,right=[i for i in x+y if i!=node]
            graph.remove(x)
            graph.remove(y)
            if left==right:
                prod*=D
                continue
            graph.append((left,right))
        assert len(graph)==3
        for r,l in graph:prod*=dot(r,l)
        return prod
    A=(1,'u','X','m',2,'v')
    B=(3,'u',4,'m','Y','v')
    term=-sum(t*v*reduce(T+V) for t,T in wick(A) for v,V in wick(B))/4
    assert s.expand(term-numerator(a,b,c,d,e,f,D))==0
    # Current exchange and both charge-conjugation operations.
    g=Gs(a,b,c,d,e,f,D)
    assert s.cancel(g+Gs(a,d,e,b,c,f,D))==0
    assert s.cancel(g+Gs(a,c,b,e,d,f,D))==0
    assert s.cancel(g-Gs(f,b,d,c,e,a,D))==0
    return s.factor(term)

def numerator(a,b,c,d,e,f,D=4):
    """Wick contraction of the two first emission graphs, including -1/8."""
    N=(a+b+e+f)*(a*f-b*e-c*d)-2*b*(a+d)*(f+c)+2*e*c*d
    if D==4:
        return N
    M=a*f*(e-3*b-c-d)+b*e*(3*b-c-d-e)+c*d*(5*b+c+d+e)
    return (D-2)*N/2+(D-4)*M/4

def primitive(a,b,c,d,e,f,D=4):
    """First radiation graph in each ordered current, with denominators."""
    return numerator(a,b,c,d,e,f,D)/(a*f*(b+c+f)*(a+b+d))

def Gs(a,b,c,d,e,f,D=4):
    """-g sum(J_12 J_34^*)/8 for s12,s13,s14,s23,s24,s34. Fixed tr(1)=4."""
    h=primitive
    return h(a,b,c,d,e,f,D)-h(a,d,e,b,c,f,D)-h(a,c,b,e,d,f,D)+h(a,e,d,c,b,f,D)

def sample(seed):
    """Generate deterministic interior phase-space points at q^2=1."""
    import numpy as np
    rng=np.random.default_rng(seed)
    p=rng.normal(size=(4,4))
    p[3,1:]=-p[:3,1:].sum(axis=0)
    p[:,0]=np.linalg.norm(p[:,1:],axis=1)
    return p/p[:,0].sum()

def matrices(D):
    import numpy as np
    from functools import reduce
    sigma=[np.array(m,dtype=complex) for m in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]
    return np.array([reduce(np.kron,[sigma[2]]*(i//2)+[sigma[i%2]]+[np.eye(2)]*((D-i-1)//2))*
                     (1 if i==0 else 1j) for i in range(D)])

def trace(p,D=4):
    """Direct Clifford representation, normalized tr(1)=4."""
    import numpy as np
    gamma=matrices(D)
    n=gamma.shape[-1]
    eta=np.array([1]+[-1]*(D-1))
    p=np.pad(p,((0,0),(0,D-4)))
    q=p.sum(axis=0)
    dp=lambda a,b:(a*eta)@b
    def contract(v):
        return np.einsum('a,aij->ij',eta*v,gamma)
    def current(i,j):
        def block(v):
            return gamma[:,None]@contract(v)@gamma[None,:]/dp(v,v)
        U=q-p[i]-p[j]
        O=(block(q-p[j])-block(q-p[i]).swapaxes(0,1))/dp(U,U)
        M=contract(p[i])@O@contract(p[j])
        res1=np.linalg.norm(np.einsum('amij,a->mij',M,eta*U))
        res2=np.linalg.norm(np.einsum('amij,m->aij',M,eta*q))
        return O,max(res1,res2)/np.linalg.norm(M)
    A,w1=current(0,1)
    B,w2=current(2,3)
    bar=gamma[0]@B.conj().swapaxes(-1,-2)@gamma[0]
    T1=np.einsum('amij,bji->amb',contract(p[0])@A@contract(p[1]),gamma)
    T2=np.einsum('aij,bmji->amb',contract(p[2])@gamma@contract(p[3]),bar)
    obs=-np.einsum('amb,amb,a,m,b->',T1,T2,eta,eta,eta)*(4/n)**2/8
    assert abs(obs.imag)<1e-11*(abs(obs.real)+1)
    return obs.real,max(w1,w2)

def invariants(p):
    import numpy as np
    eta=np.array([1,-1,-1,-1])
    return tuple(2*(p[i]*eta)@p[j] for i,j in itertools.combinations(range(4),2))


def check():
    import numpy as np
    derive()
    rows=[]
    for D in (4,6,8):
        for i in range(10):
            p=sample(i)
            k=invariants(p)
            assert min(k)>0 and abs(sum(k)-1)<1e-12
            y,w=trace(p,D)
            x=Gs(*k,D)
            rel=abs(x-y)/abs(y)
            assert w<1e-12 and rel<2e-12
            rows.append(dict(D=D,seed=i,sij=list(map(float,k)),analytic=float(x),
                             clifford=float(y),rel=float(rel),ward=float(w)))
    for D in (4,6,8):
        data=[row for row in rows if row['D']==D]
        print('D =',D, 'max relative',max(row['rel'] for row in data),
              'max normalized Ward',max(row['ward'] for row in data))
    return rows

if __name__=='__main__':
    from pathlib import Path
    import json
    out=Path(__file__).resolve().parents[1]/'results'/'singlet_born.json'
    out.write_text(json.dumps(dict(order=['s12','s13','s14','s23','s24','s34'],
                                   normalization='-g_mn sum J_f^m J_h^{n*} / 8',
                                   checks=check()),indent=2)+'\n')
