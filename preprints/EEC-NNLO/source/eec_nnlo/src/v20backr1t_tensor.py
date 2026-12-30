"""Tensor reduction of the interior three-mass triangles through b^1."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_triangle import *
G=Ctx.get(('r','x','y'))
r,X,Y=G.gens()
U=X-Y;A=(1-X)*(1-Y);D=X*Y;H=1-A-D
XZ=(X,Y,1-X,1-Y)
O=G.constant(0);I=G.constant(1)
N=3
den=r**N
interpath=results/'v20backr1t_tensor.jsonl.gz'
def tup(v):
    if isinstance(v,int):v=I*v
    return v
def combine4(*terms):
    # A common power of 1/(X-Y). Coefficients are b times their Laurent series.
    top=max(k for k,*_ in terms)
    out=[O]*4
    for k,P,t in terms:
        t=t*U**(top-k)
        for j,h in enumerate(P):
            if h:out[j]+=h*t
    return top,tuple(t%den for t in out)
def row(P,t):
    return (*P,t)
def inv(a,d=1):
    assert a
    return sum((Q((-d)**j,a**(j+1))*r**j for j in range(N)),O)
@cache
def boundary(i,j,s=0):
    # unit, A^b, D^b
    v=prod((t+r for t in range(1,i+1)),start=I)*prod((t+r for t in range(1,j+1)),start=I)
    for t in range(1,i+j+2):v=(v*inv(t,2))%den
    a=[O]*4;a[s]=v
    return 0,tuple(a)
@cache
def logmoment(i,j):
    return combine4(row(boundary(i,j),inv(i+j+2,2)),
                    row(tensor(i+1,j),A*inv(i+j+2,2)),row(tensor(i,j+1),D*inv(i+j+2,2)))
@cache
def pair(i,j):
    # Gradient of F = (A,D) + [[-2A,H],[H,-2D]] (alpha,gamma).
    T=tensor(i,j)
    v=combine4(row(boundary(i,j),1),row(T,-A),
        row(logmoment(i-1,j),-i)if i else row(boundary(0,j,2),-1))
    w=combine4(row(boundary(i,j),1),row(T,-D),
        row(logmoment(i,j-1),-j)if j else row(boundary(i,0,1),-1))
    def linear(a,b0):
        k,V=combine4(row(v,a),row(w,b0))
        return k+2,V
    return linear(2*D,H),linear(H,2*A)
@cache
def tensor(i,j):
    if not i+j:return 1,(O,O,O,r)
    if i:return pair(i-1,j)[0]
    return pair(i,j-1)[1]
def matrix_check(bound=5):
    for i in range(bound):
        for j in range(bound-i):
            v=pair(i+1,j)[1];w=pair(i,j+1)[0]
            assert not any(combine4(row(v,1),row(w,-1))[1])
def layers(path=ibppath,switch=False):
    C=Ctx.get(('r','x','y','a','g'))
    t,u,v,f,h=C.gens();w=1-f-h
    F=f*h+f*w*(1-u)*(1-v)+w*h*u*v
    data={}
    for _,c,_,M,L,p,P0 in iter_raw(path):
        if direction(M)is None:continue
        a0=mass(M[1]);V=(u,v,1-u,1-v)
        i,j=(a0[k]for k in (0,1))
        uu,vv=V[2*i],V[1+2*j]
        pp=[p[2*i],p[1+2*j],p[2-2*i],p[3-2*j]]
        if switch:uu,vv=V[1+2*i],V[2*j];pp=[pp[1],pp[0],pp[3],pp[2]]
        P1=P0.compose(uu,vv,t,f,w,h)
        assert L in (-1,0,1)
        if L==-1:P1=P1*F*(1-t+t**2)
        if not L:P1=-P1
        P1=P1*(1-t+t**2)/2
        k=c,int(L==1)
        if k in data:
            q,W=data[k];z=tuple(map(min,zip(pp,q)))
            P1=P1*mon(V,sub(pp,z))+W*mon(V,sub(q,z));pp=z
        data[k]=tuple(pp),P1%t**3
    return data
def interior_data(switch=False,path=ibppath):
    data=layers(path,switch)
    out={}
    for (c,idx),(p,P0)in sorted(data.items()):
        rows=defaultdict(dict)
        for ex,v0 in P0.terms():
            t=tuple(map(int,ex));rows[t[3:]][t[:3]]=v0
        terms=[]
        if c in out:
            q,U0=out[c];pp=tuple(map(min,zip(p,q)))
            terms.append(row(U0,mon(XZ,sub(q,pp))))
        else:pp=p
        for (i,j),W in rows.items():
            T=tensor(i,j)if idx else logmoment(i,j)
            terms.append(row(T,G.from_dict(W)*mon(XZ,sub(p,pp))))
        out[c]=pp,combine4(*terms)
    return out
def normalform(switch=False):
    for c,(p,(n,(W,E,F,T)))in sorted(interior_data(switch).items()):
        # exp(b logA), exp(b logD), D0+b D1. Universal regular prefactor restored later.
        assert not T.subs({'r':0})
        for name,V in [('1',W+E+F),('a',E*r),('d',F*r),('aa',E*r**2),('dd',F*r**2),('f',T),('g',T*r)]:
            for k in range(3):
                L=G.from_dict({(0,int(i),int(j)):v for (m,i,j),v in V.terms()if int(m)==k})
                if not L:continue
                q=list(p);r0=n
                for m,Z0 in enumerate(XZ):
                    while not L%Z0:q[m]+=1;L//=Z0
                while r0 and not L%U:r0-=1;L//=U
                if switch:L=L.compose(r,Y,X)*(-1)**(r0+int(name in ('f','g')));q=[q[1],q[0],q[3],q[2]]
                yield c,k-1,name,tuple(q),r0,L
def storetensor():
    matrix_check()
    alt=sorted(normalform(True),key=lambda o:o[:3])
    def rows():
        for i,(c,j,w,p,n,V)in enumerate(sorted(normalform(),key=lambda o:o[:3])):
            assert (c,j,w,p,n,V)==alt[i]
            print(c,j,w,p,n,len(V),flush=True)
            yield [c,j,w,p,n,[[int(z[1]),int(z[2]),str(u)]for z,u in V.terms()]]
    save_lines(interpath,rows())
def readtensor():
    with gzip.open(interpath,'rt',encoding='utf8')as f:
        for line in f:
            c,k,w,p,n,table=json.loads(line)
            yield c,k,w,tuple(p),n,[(i,j,Q(q))for i,j,q in table]
if __name__=='__main__':storetensor()
