"""Simplex IBP in the exactly two-direction hard kinematics."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_raw import *
from itertools import permutations
ibppath=results/'v20backr1t_ibp.jsonl.gz'
zero4=(0,0,0,0)
def add(p,q):
    return tuple(a+b for a,b in zip(p,q))
def sub(p,q):
    return tuple(a-b for a,b in zip(p,q))
def mass(m):
    # kinematic factors [X,Y,1-X,1-Y], None for zero.
    return {3:(0,0,1,1),5:(0,1,1,0),10:(1,0,0,1),12:(1,1,0,0),
            7:(0,0,1,0),11:(0,0,0,1),13:(0,1,0,0),14:(1,0,0,0),15:zero4}.get(m)
def xy(m):
    return (m&1)*2+(m&2)//2+(m&4)*2+(m&8)//2
@cache
def canonical(M):
    def rev(M):
        return tuple(m^M[-1]for m in M[::-1])
    return min((Q,r,t)for r,N in enumerate((M,rev(M)))for t,Q in enumerate((N,tuple(map(xy,N)))))
def mon(H,p):
    assert min(p)>=0
    return prod((h**j for h,j in zip(H,p)if j),start=H[0]**0)
def merge(data,key,p,P):
    if not P:return
    if key in data:
        q,Q=data[key]
        if q!=p:
            H=base(key[1])[2];r=tuple(map(min,zip(q,p)))
            P=Q*mon(H,sub(q,r))+P*mon(H,sub(p,r))
            p=r
        else:P=P+Q
    data[key]=p,P
def push(todo,c,M,L,p,P):
    if not P:return
    N,r,t=canonical(M)
    if r or t:
        x,y,b,*u=base(N)[0].gens()
        if t:x,y=y,x;p=p[1],p[0],p[3],p[2]
        P=P.compose(x,y,b,*(u[::-1]if r else u))
    merge(todo,(c,N,L),p,P)
def clean(M,p,P):
    out=list(p)
    for j,h in enumerate(base(M)[2][:4]):
        while P:
            D,R=divmod(P,h)
            if R:break
            out[j]+=1;P=D
    return tuple(out),P
def det(M):
    if len(M)==1:return M[0][0]
    return sum((-1)**i*u*det([r[:i]+r[i+1:]for r in M[1:]])for i,u in enumerate(M[0])if u)
@cache
def direction(M):
    B,C,H,F,_=base(M)
    X,Y,A,D,b,*U=H;one=B.constant(1)
    if len(M)==3:
        if not all(mass(i^j)is not None for i,j in combinations(M,2)):return
        a,d,e=(mon(H,mass(i^j))for i,j in combinations(M,2))
        # S lambda = 1, S = Hessian F. The denominator is 2 a d e.
        v=(e*(a+d-e),d*(a+e-d),a*(d+e-a))
        h=a*d*e*2
    else:
        if len(M)<4:return
        options=[]
        for ids in combinations(range(len(M)),4):
            cols=[]
            for j in ids:
                m=M[j]
                u=(A if m&1 else 0)+(X if m&8 else 0)
                v=(D if m&2 else 0)+(Y if m&4 else 0)
                cols.append((one,u,v,u*v))
            S=list(map(list,zip(*cols)))
            h=det(S)
            if not h:continue
            v=[B.constant(0)]*len(M)
            for k,i in enumerate(ids):
                v[i]=(-1)**(3+k)*det([r[:k]+r[k+1:]for r in S[:3]])+B.constant(0)
            ph,r=clean(M,zero4,h)
            if not r.is_constant():continue
            options.append((sum(ph),sum(len(x)for x in v),ids,v,h))
        if not options:return
        *_,v,h=min(options)
        assert not sum(v)
    assert sum(v[i]*F.derivative(i+3)for i in range(len(M)))==h*sum(U),(M,v,h,F)
    p,a=clean(M,zero4,h)
    assert a.is_constant(),(a,M)
    return tuple(x/a.leading_coefficient()for x in v),p
@cache
def graph(M):
    edges0=[(i,j,mass(m^n))for (i,m),(j,n)in combinations(enumerate(M),2)if mass(m^n)is not None]
    if not edges0:return
    i,j,r=edges0[0]
    U=tuple(k for k,m in enumerate(M)if mass(m^M[j])is not None)
    V=tuple(k for k,m in enumerate(M)if mass(m^M[i])is not None)
    S=tuple(k for k in range(len(M))if k not in U+V)
    assert len(U)*len(V)==len(edges0)and len(U)+len(V)+len(S)==len(M)and max(len(U),len(V))<=2,M
    z=tuple(map(min,zip(*(m for _,_,m in edges0))))
    def block(a,h):
        if len(a)==1:return a,None
        p,q=(mass(M[k]^M[h])for k in a)
        if sum(p)<sum(q):a=a[::-1];p,q=q,p
        v=sub(p,q)
        assert sum(v)==1 and min(v)>=0,(M,v)
        return a,v.index(1)
    I,r=block(U,j);J,s=block(V,i)
    H=base(M)[2];W=H[5:]
    def linear(I,r):
        return W[I[0]]if r is None else H[r]*W[I[0]]+W[I[1]]
    assert mon(H,z)*linear(I,r)*linear(J,s)==base(M)[3]
    return z,I,r,J,s,S
def descend(todo):
    out={};ct=Counter()
    while todo:
        key=max(todo,key=lambda t:(len(t[1]),t[2]))
        c,M,L=key;p,P=todo.pop(key)
        if not P:continue
        N=len(M)
        if not base(M)[3]:continue
        d=direction(M)
        if d is None or (N==3 and L<=1):
            p,P=clean(M,p,P)
            if d is None:graph(M)
            ct['tri'if d else 'beta']+=len(P)
            merge(out,key,p,P)
            continue
        v,w=d
        B,C,H,F,_=base(M)
        p=sub(p,w);b=H[4];U=H[5:];h=sum(v)
        Q=sum(((a-h*U[i])*P.derivative(i+3)for i,a in enumerate(v)),B.constant(0))
        if h:Q+=P*h*(2*(L-1-b)-N+1)
        push(todo,c,M,L-1,p,Q)
        for i,a in enumerate(v):
            if not a:continue
            R=tuple(m^M[int(not i)]for j,m in enumerate(M)if j!=i)
            C=base(R)[0]
            t=list(C.gens());t.insert(3+i,C.constant(0))
            push(todo,c,R,L-1,p,(P*a).compose(*t))
    return out,ct
def main(path=rawpath):
    todo={};t0=time.monotonic()
    for n,(i,c,sd,M,L,p,P)in enumerate(iter_raw(path)):
        push(todo,c,M,L,p,P)
        if n%500==0:print('merged',i,n,len(todo),round(time.monotonic()-t0,2),usage(),flush=True)
    print('full',len(todo),sum(len(P)for p,P in todo.values()),round(time.monotonic()-t0,2),usage(),flush=True)
    def rows():
        for col in range(7):
            data={k:todo.pop(k)for k in list(todo)if k[0]==col}
            out,T=descend(data)
            for (c,M,L),(p,P)in sorted(out.items()):
                yield [-1,c,0,M,L,p,[[list(map(int,j)),str(w)]for j,w in P.terms()]]
                if direction(M):print('tri',c,M,L,p,len(P),flush=True)
            print('reduced',col,len(out),T,round(time.monotonic()-t0,2),usage(),flush=True)
    save_lines(ibppath if path==rawpath else results/'v20backr1t_trial_ibp.jsonl.gz',rows())
if __name__=='__main__':main(rawpath if len(sys.argv)==1 else results/'v20backr1t_trial.jsonl.gz')
