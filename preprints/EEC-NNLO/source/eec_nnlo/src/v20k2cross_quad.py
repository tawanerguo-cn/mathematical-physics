"""Legendre-Mellin quadrature of the v9 sphere representation at order b^2."""
from functools import lru_cache
import json
import sys
from time import perf_counter
from flint import arb as A,arb_poly as P,arb_mat as Mat,ctx
import v20k2cross as src

DEG = 4
def mul(*items):
    a = items[0]
    for b in items[1:]:
        a = (a*b).truncate(DEG+1)
    return a

def inv(a,d):
    """1/(a+bd)."""
    return P([A(-d)**i/A(a)**(i+1) for i in range(DEG+1)])

def exp(x):
    return P([1,x,x**2/2,x**3/6,x**4/24])

def constants():
    Z,T,U = (A(i).zeta() for i in (2,3,4))
    pref = P([24,0,0,16*T])
    bubble = 2*P([1,0,-Z,2*T,(Z**2-7*U)/2])
    return pref,bubble

def hyper(N):
    """2F1(2b,1;1+b;u). Each coefficient is a polynomial of u."""
    term = P([1])
    H = [[A(not k)] for k in range(DEG+1)]
    for n in range(1,N+1):
        term = mul(term,P([n-1,2]),inv(n,1))
        for k in range(DEG+1):
            H[k].append(term[k])
    return [P(row) for row in H]

def grid(n):
    points = [A.legendre_p_root(n,i,weight=True) for i in range(n)]
    X = [(x+1)/2 for x,w in points]
    L = []
    for x,w in points:
        l = [A(1),x]
        for j in range(1,n-1):
            l.append(((2*j+1)*x*l[-1]-j*l[-2])/(j+1))
        L.append([(2*j+1)*w*f/2 for j,f in enumerate(l)])
    def weights(shift,d):
        m = inv(shift+1,d) if shift==0 else P([A(1)/d])
        moments = [m]
        for j in range(n-1):
            m = mul(m,P([shift-j,d]),inv(shift+j+2,d))
            moments.append(m)
        return [sum((q*a for q,a in zip(v,moments)),P([])) for v in L]
    return X,weights(0,4),[None]+[weights(-1,d) for d in (1,2,3)]

def rational(table,X):
    n = len(X)
    p = max(max(i,j) for row in table for data in row if data for i,j,*_ in data[-1])+1
    V = Mat([[v**k for k in range(p)] for v in X])
    vt = V.transpose()
    # All denominators are powers of D,1+s,1+t,1+st and possibly 1+b.
    @lru_cache(None)
    def den(j,k,l,m):
        return [[1/((1+s+s*t)**j*(1+s)**k*(1+t)**l*(1+s*t)**m) for t in X] for s in X]
    def level(data):
        if not data:
            return None
        spin,j,k,l,m,terms = data
        count = 1+max(q for i,h,q,a,c in terms)
        U = [Mat(p,p) for _ in range(count)]
        for i,h,q,a,c in terms:
            U[q][i,h]=A(a)/c
        return den(j,k,l,m),[V*u*vt for u in U],(inv(1,1) if spin else P([1]))
    return [[level(z) for z in row] for row in table]

def spot(data,i,j):
    if data is None:
        return P([])
    den,T,f = data
    return mul(P([v[i,j] for v in T]),f)*den[i][j]

def numerical(n,N=248):
    start = perf_counter()
    X,S,T = grid(n)
    pref,bubble = constants()
    H = hyper(N)
    out = [A(0) for col in src.COLS]
    for perm,table in src.sector_data():
        W = rational(table,X)
        reflected = perm[2]==0
        slope = 1 if perm[2]==2 else 3
        for i,s in enumerate(X):
            base = mul(pref,S[i])
            for j,t in enumerate(X):
                D = 1+s+s*t
                xyz = [None]*3
                for index,a in zip(perm,[A(1),s,s*t]):
                    xyz[index] = a/D
                x,y,r = xyz
                U = (x if reflected else y*r)/((1-y)*(1-r))
                assert 0<U<A('0.75001')
                F = P([w(U) for w in H])
                B = mul(base,T[2][j],bubble,exp(-6*D.log()))
                PP = mul(base,T[slope][j],exp((x**3*y**3*r/((1-r)**2*s**4*t**slope)).log()))
                G = mul(PP,F)
                if reflected:
                    G = mul(base,T[2][j],bubble,exp(((x*y*(1-y))**2/(s**4*t**2)).log()))-G
                for c,row in enumerate(W):
                    for factor,record in zip((B,PP,G),row):
                        if record:
                            out[c] += (factor*spot(record,i,j))[DEG]
    print('n',n,'N',N,'seconds',round(perf_counter()-start,2),flush=True)
    return out

def run(grids):
    import sympy as sp
    data = json.loads((src.ROOT/'results/v20k2.json').read_text(encoding='utf-8'))
    ref = [A(str(sp.sympify(data[name[0]][name[1:]]['2']).evalf(65))) for name in src.COLS]
    rows = []
    for n in grids:
        N = 170 if n<=22 else 330
        ans = numerical(n,N)
        diff = [abs(v.mid()-w) for v,w in zip(ans,ref)]
        print([x.str(20) for x in ans],[x.str(5) for x in diff],flush=True)
        rows.append(dict(grid=n,hyper=N,eps2=[v.str(45) for v in ans],gaps=[x.str(10) for x in diff]))
    return dict(columns=src.COLS,normalization='K2;3, CDR, alpha_s/(4pi), b=-epsilon. Only [b^2].',
                source='results/v9factor.json',radii='Fixed polynomial and fixed nodes only. Gaps are numerical checks.',
                references=[x.str(55) for x in ref],rows=rows)

if __name__=='__main__':
    with ctx.workdps(88):
        report = run([int(n) for n in sys.argv[1:]] or [18,34,54])
    if not sys.argv[1:]:
        assert all(A(x)<A('1e-20') for x in report['rows'][-1]['gaps'])
        (src.ROOT/'results/v20k2cross_quad.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
