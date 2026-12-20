"""Quartet with two three-body masses. Shift all polynomial numerators to one Legendre transform."""
from v20master_anti import *
from v20master_general import trace_blocks
from math import prod
from time import monotonic

def data(ids=(590,602)):
    return [(i,e,T)for i,e,T in read()if i in ids]

def initial(h,M=15,p=6,N=100):
    # nu=3 h+M, P=eta+p. I0 follows from a rapidly convergent unit 3F2.
    if M<20:
        raw=initial(h,20,p,N)
        W=shifts(h,20,p)(M,p)
        f,g=[sum(v*half**k*raw.v[j,0]for (k,j),v in row.items()) for row in W]
        nu=3*h+M
        P=2*h+1+p
        K=(nu+P)*(nu+1-P)
        return Sys(Mat([[0,1,0],[0,1-P,0],[0,0,0]]),
                   Mat([[P,0,0],[K,0,-1],[0,0,0]]),Mat([[f],[g],[1]]))
    nu=3*h+M
    P=2*h+1+p
    H=nu+2-P
    term=C(1)/(nu+1)**2
    I=term
    for k in range(5*N):
        term*=(H+k)*(1+k)/(nu+2+k)**2
        I+=term
    K=(nu+P)*(nu+1-P)
    a=I;G=C(0);u=C(1)
    for n in range(2*N):
        a=(u+(n*(n+2*P-1)-K)*a)/(2*(n+1)*(n+P))
        u=u*(n+P)/(2*(n+1))
        I+=a;G+=a*(n+1)
    return Sys(Mat([[0,1,0],[0,1-P,0],[0,0,0]]),
               Mat([[P,0,0],[K,0,-1],[0,0,0]]),Mat([[half**P*I],[half**P*G],[1]]))

def scalar(c):return {(0,2):C(c)}
def add(*args):
    d=defaultdict(lambda:C(0))
    for m,s,k in args:
        for (l,i),c in m.items():d[l+k,i]+=s*c
    return dict(d)

def shifts(h,M,p0):
    # F=L^P I, G=x L^P d_x I. Keys are powers of L and base component.
    @lru_cache(None)
    def dual(m,p):
        if m==M and p==p0:return {(0,0):C(1)},{(0,1):C(1)}
        assert m<=M and p<=p0,(m,p)
        if p<p0:
            f,g=dual(m,p+1)
            P=2*h+1+p
            nu=3*h+m
            K=(nu+P)*(nu+1-P)
            return (add((scalar(1),1/K,0),(f,P**2/K,-1),(f,-2*P**2/K,0),(g,-P/K,0)),
                    add((f,P,-1),(f,-P,0)))
        nu=3*h+m+1
        d=-nu
        f,g=dual(m+1,p)
        P=2*h+1+p
        K=(nu+P-1)*(nu+2-P)
        a=2*(1+(P-2)/d)/K
        c=1+2*(P-1)/d+a*(P-1)**2
        u=-2/d-a*(P-1)
        e=2*(P-nu-1)
        return (add((scalar(1),a,1),(f,c,0),(f,-2*c,1),(g,u,1)),
                add((f,e,0),(f,-e,1),(g,1,0),(g,-2,1),(scalar(1),-2/d,0),(scalar(1),2/d,1)))
    return dual

# The auxiliary polynomial variables J,X,R,T stand for 1/(S+c), x, 1/w, 1/(1-w).
ring=Ring.get(tuple('adyzUVJXRTSC'))
a,d,y,z,U,V,J,X,Rw,Tw,S0,C0=ring.gens()
def compact(G):
    # q^u alpha^a (1-alpha)^v = x^u alpha^(a-u) (1-alpha)^v.
    W=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (l,u,a,g,v),row in G.items():
        for j in range(u+1):
            for k in range(v+1):
                m=comb(u,j)*comb(v,k)*(-1)**(j+k)
                dest=W[l+j,0,a-u+k,g,0]
                for key,w in row.items():dest[key]+=w*m
    return W
@lru_cache(None)
def symmetrize(i,j):
    if i>j:return symmetrize(j,i)
    if i:return (C0+X*S0)**i*symmetrize(0,j-i)
    if j==0:return ring.constant(1)
    if j==1:return (1+S0)*Q(1,2)
    return (1+S0)*symmetrize(0,j-1)-(C0+X*S0)*symmetrize(0,j-2)

@lru_cache(None)
def shell(A,D):
    K=(V-X)*(a+d)+(U-X)*(y+z)+(a+d)*(y+z)*(1-X*J)+X*J*(a*y*Rw+d*z*Tw)
    n=tuple(-i for i in A+D)
    top=sum(n)
    assert min(n)>=0
    terms=[]
    for t in range((top+1)//2,top+1):
        f=Q(prod(factorial(j)for j in n)*(-1)**(t+top),factorial(t))
        for m,c in (K**t).terms():
            if tuple(m[:4])!=n:continue
            i,j,g,k,r,s=map(int,m[4:10])
            terms.append((t,i,j,g,k,r,s,c*f))
    return terms

@lru_cache(None)
def lift(kernel):
    p,o,A,D,a,d,r,s,l,e,f=kernel
    assert r==s==1
    out=defaultdict(Q)
    for t,i,j,g,k,x,y,c in shell(A,D):
        for L,w in symmetrize(i+e,j+f).terms():
            _,_,_,_,_,_,_,z,_,_,q,b=map(int,L)
            wt=(p+t,o+g,-l,a-x,d-y)
            P=p+t-b
            m=P-1+o+g-l-q
            out[wt,m,P,z+k]+=c*w
    return [(k,c)for k,c in out.items()if c]

def compile0(T):
    tmp=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        for c,n,m,v,d in rows:
            for kernel,(f,u,al,s,inv,hp),w in trace_blocks(e,m):
                tmp[kernel,f,u,al,s,inv,hp][idx,colors[c],n]+=Q(v,d)*w
    tab=defaultdict(lambda:defaultdict(Q))
    for (k,f,u,al,s,inv,hp),qq in tmp.items():
        for (wt,m,P,z),v in lift(k):
            assert z+f>=0
            row=tab[wt,m,P,z+f,u,al,s,inv,hp]
            for key,a in qq.items():
                if a:row[key]+=a*v
    return {k:{q:c for q,c in w.items()if c}for k,w in tab.items()if any(w.values())}

def simplify(tab,h,M=15,p0=6):
    d=shifts(h,M,p0)
    G=defaultdict(lambda:defaultdict(lambda:C(0)))
    eta=2*h+1
    @lru_cache(None)
    def weight(wt):
        p,o,k,x,y=wt
        return mult(eta,p)*mult(h+o,k)*mult(h,x)*mult(h,y)/mult(2*h,x+y)
    for (wt,m,P,z,u,al,s,inv,hp),D in tab.items():
        t=weight(wt)*h**hp
        for (idx,c,j),a in D.items():
            G[m,P,z,u,al,s,inv][idx,c]+=t*(h-1)**j*a
    W=defaultdict(lambda:defaultdict(lambda:C(0)))
    for (m,P,z,u,al,s,inv),Q0 in G.items():
        for (l,k),a in d(m,P)[0].items():
            for y in range(z+1):
                t=a*comb(z,y)*(-1)**y
                for key,w in Q0.items():W[l+y-P,u,al,s,inv][key,k]+=w*t
    return W

def transfer0(h,table,N,angles=('0.5',),shift=None):
    p0=max(t[2]for t in table)
    M=max(t[1]for t in table)
    base=initial(h,M,p0,N)
    G=simplify(table,h,M,p0)
    return outer(base,G,0,h,N,angles,shift)

if __name__=='__main__':
    import json
    t=monotonic()
    ctx.prec=212
    table=compile0(data())
    print(len(table),min(q[1]for q in table),max(q[1]for q in table),max(q[2]for q in table),monotonic()-t,flush=True)
    h=C('6.375');x=C('.0032');q=C('.4');al=C('.008');s=C('.32')
    p0=max(t[2]for t in table)
    G=simplify(table,h,15,p0)
    print('G',len(G),min(j[0]for j in G),max(j[0]for j in G),monotonic()-t,flush=True)
    f=initial(h,15,p0,130)
    Y=f.values(['.0032'],130,True)['.0032']
    V=defaultdict(lambda:C(0))
    for (k,u,r,n,l),d in G.items():
        w=(1-x)**(k-2*h-1)*q**u*al**r*(1-s)**n*(1-al)**l*B(h,h)
        for (key,i),v in d.items():V[key]+=v*w*Y[i,0]
    ref=json.loads((root/'results/v20master_trace.json').read_text(encoding='utf8'))
    for row in ref['rows']:
        for col,v in row['inner'].items():
            if (row['id'],col)in V:
                y=V[row['id'],col]
                print(row['id'],col,v,y.str(14),float((y/v-1).real))
    print(monotonic()-t,flush=True)
