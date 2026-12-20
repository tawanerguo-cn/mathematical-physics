"""Mirror correction on l=0. The angular indices i,j are shifted by s*b."""
from v20backgap01_energy import *
from v20rvjet_rat import Series
from math import factorial
S=s.Symbol('S')

def connection(tag,d,e):
    # Theta=(1-t)/P [or (1-t)/(PQ)] and 1-Theta=t^m(1-w)[w]/P[Q].
    # The auxiliary factor ((1-w)/P)^(d*s*b) leaves the resonant t=1 exponent fixed.
    C=int(tag=='C');m=1+C
    I=s.eye(2)
    A=s.Matrix([[0,S],[0,-1]])
    B=s.Matrix([[0,0],[-2+2*S,-1+S]])
    return [I*(m*(1-S)+e*S)+m*B, I*(1-S-e*S)+A,
            I*(1 if C else S)+C*B, I*(1-S+d*S)+B,
            I*(-2+2*S-d*S)-A-B, C*(-I*S-A-B)]

def check():
    for tag in 'AC':
        for d,e in product((1,-1),repeat=2):
            V=connection(tag,d,e)
            T=push(V)
            for name,M in zip(('W0','W1','T0','T1'),V[2:4]+T[:2]):
                print(tag,d,e,name,s.factor(M.det()),flush=True)



@cache
def angular(x,y,a,c,r,p):
    # A=Y+rX, C=(1+r)A-r. Keep X and Y exponents intact.
    out=Counter()
    def rec(X,Y,A,C,R,P,v=1):
        for k,u in angular(X,Y,A,C,R,P).items():out[k]+=v*u
    if c>0:
        rec(x,y,a+1,c-1,r,p+1);rec(x,y,a,c-1,r+1,p,-1)
    elif a>0:
        rec(x,y+1,a-1,c,r,p);rec(x+1,y,a-1,c,r+1,p)
    elif a and c:
        rec(x,y,a+1,c,r-1,p+1);rec(x,y,a,c+1,r-1,p,-1)
    else:out['A'if a else 'C'if c else 'G',-x,-y,-a-c,r,p]=1
    return {k:v for k,v in out.items()if v}

def logtable(k):
    tab=defaultdict(dict)
    for col,rt,d,q0 in rows(k):
        x,y,z,g,i,j,l,r,L,B,p,T,a,c=d
        if l>0:continue
        assert l in (0,-1)
        c0=R(P([Q(v)for v in q0]))
        extra=[(r,p,a,c,R(1))] if not l else [
            (r,p,a,c,R(L)),(r+1,p,a,c,R(B)),(r,p+1,a,c,T-2*b),
            (r,p,a-1,c+1,R(a))]
        for (dx,dy,dz,dm),w0 in tensor(g,i,j).items():
            if z+dz>=0:continue
            m=x+y+g+a+c+dm
            for r0,p0,a0,C,t in extra:
                if not t:continue
                for (tag,*key),w in angular(x+dx,y+dy,a0,C,r0,p0).items():
                    put(tab[tag],(col,z+dz,m,*key),c0*w0*w*t)
    return {k:{i:v for i,v in q.items()if v}for k,q in tab.items()}

def outG(z,m,q):
    return gamma(((1+z,1),(2+m,2-2*q),(-z-m-2,-2+2*q)),
                 ((-z,0),(-1-m,-1+2*q),(3+z+m,3-2*q)))
@cache
def cont(i,j,q):
    # (F,D=theta*dF/dtheta), columns F0, D0/(q*b).
    # powers of theta and (1-theta)
    a=q*b;c=1+b;y=(2-2*q)*b
    f={(0,0,0):R(1)}
    D={(0,0,1):a}
    def mul(t,u=1,x=0,z=0):return {(i+x,j+z,k):v*u for (i,j,k),v in t.items()if v and u}
    def plus(*args):
        t={}
        for w in args:
            for k,x in w.items():put(t,k,x)
        return {k:x for k,x in t.items()if x}
    for n in (i,j):
        for p in range(abs(n)):
            if n>0:
                F=plus(f,mul(D,1/a))
                D=plus(D,mul(D,(1-c)/a,0,-1),mul(D,(a+y)/a,1,-1),mul(f,y,1,-1))
                a+=1
            else:
                F=plus(f,mul(D,1/(c-a),0,1),mul(f,-y/(c-a),1))
                D=plus(mul(f,a-1),mul(F,1-a))
                a-=1
            f=F
        a,y=y,a
    return f

def gamma0(params,q):
    i,j,n=params
    return gamma(((i+j+n-1,2*q-1),(1-i,1-q)),((1,1),(j,q),(n,0)))
def wtable(tag,tab,q):
    out={}
    C=int(tag=='C')
    for (col,z,m,i,j,n,r,p),v in tab.items():
        u,g=outG(z,m,q)
        h0,H=gamma0((i,j,n),q)
        N=i+j+n
        for (a,c,k),w in cont(i,2-N,q).items():
            # (1-t), P=1-t*w, Q=1-t*(1-w) and t powers in the Feynman expression.
            powers=((1+C)*(1-j-n)+r-1+(1+C)*c,1-i+C*n-r-p-1+a,
                    (-n if C else j-1)+C*c,-j+c,N-2-a-c,C*(-i-a-c))
            put(out,(powers,k,(col,combine(H,g))),v*u*w*h0)
    return {k:v for k,v in out.items()if v}


def denominator(q):return (1-q)**3*(1-2*q)
def weights(cap=5):
    # Recover the Taylor coefficients at S=0 of the rational prefactors.
    y=P([0,1]);pts=tuple(range(2,cap+7))
    full=denominator(y)
    out=[]
    for a in pts:
        p=P([1])
        for v in pts:
            if v!=a:p=p*(y-v)/Q(a-v)
        p=p*denominator(a)
        z=Series(p.coeffs(),prec=5)/Series(full.coeffs(),prec=5)
        out.append((a,[z[i] for i in range(5)],p(pts[-1]+1)/denominator(pts[-1]+1)))
    return out,pts[-1]+1

def interpolate(tag,tabs,cap=5):
    w,qm=weights(cap)
    raw=defaultdict(dict);t0=monotonic()
    for q,coeff,cross in w+[(qm,[0]*5,-1)]:
        for power in (3,2):
            t=tabs[power][tag]
            W=wtable(tag,t,q)
            assert len({g for p,i,(col,g)in W})==1
            for (p,i,(col,g)),v in W.items():
                x=cv(v)
                assert x.valuation()>=1
                y=Series(x.coeffs(),prec=cap+1)
                if not y.length():continue
                for j,c in enumerate(coeff+[cross]):
                    if c:
                        z=raw[j]
                        key=(p,i,(col,power))
                        z[key]=z.get(key,0)+y*c
        print('interp',tag,q,round(monotonic()-t0,2),flush=True)
    bad=[(k,str(v))for k,v in raw[5].items()if v.length()]
    assert not bad,bad[:3]
    out={}
    for j in range(5):
        for (p,i,G),v in raw[j].items():
            if v.length():out[p,i+2*j,G]=v
    return out

def putw(tag,cap,x):
    import gzip
    content=[[p,i,g,list(map(str,q.coeffs()))]for (p,i,g),q in x.items()]
    path=results/f'v20backgap01_log{tag}{cap}.json.gz'
    path.write_bytes(gzip.compress(json.dumps(content,separators=(',',':')).encode(),mtime=0))
def getw(tag,cap):
    import gzip
    path=results/f'v20backgap01_log{tag}{cap}.json.gz'
    content=json.loads(gzip.decompress(path.read_bytes()))
    return {(tuple(p),i,tuple(g)):Series(list(map(Q,q)),prec=cap+1)for p,i,g,q in content}

def prepare(cap=5):
    tabs={k:logtable(k)for k in [2,3]}
    for tag in 'AC':
        v=interpolate(tag,tabs,cap)
        print('complete',tag,len(v),flush=True)
        putw(tag,cap,v)

if __name__=='__main__':
    install(865)
    prepare(int(sys.argv[1])if len(sys.argv)>1 else 6)
