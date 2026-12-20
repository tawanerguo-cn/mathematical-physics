"""Two angular faces of the ordered Mellin transform with linear energy partition."""
from v20np5fa_real import cells
from v20np5fa_kernels import save
from v20pure import cauchy
from functools import lru_cache
from mpmath import mp
import numpy as np
import sys,time
def combine(A,B):return tuple(sorted(A+B))
def splits(c):
    m,n,k,i,j,t,side,energy,sh=map(int,c[:9])
    if not t:
        a=(i+(1 if side&1 else -1))%5
        b=(j+(1 if side&2 else -1))%5
        if a!=b:return [((a,),(i,)),((b,),(j,))]
        q,p=(i,j)if sh==1 else(j,i)
        return [((a,),(q,)),((a,q),(p,))]
    u,v=(j,i)if side else (i,j)
    l=(u-1)%5;r=(v+1)%5
    if t==1:return [((l,),(u,)),((l,u),(v,))]
    if t==2:return [((l,),(u,)),((r,),(v,))]
    if t==3:return [((r,),(v,)),((r,v),(u,))]
    return [((u,),(v,)),((u,v),(l if t==4 else r,))]
def parents(c):
    V={j:(j,)for j in range(5)}
    for p,q in splits(c):
        a=combine(p,q)
        for i in a:V[i]=a
    return [V[int(k)]for k in c[:3]]
def quark(G):return int(0 in G or 4 in G)
def count(G):return len(G)-quark(G)
def spin_weights(c,energy):
    def weights(p,q):
        a=sum(energy[k]for k in p);b=sum(energy[k]for k in q);x=a/(a+b)
        y=1-x
        return 1+(x if quark(p)else y)**2 if quark(p+q)else 2*(1-x*y)**2
    (p,q),(u,v)=splits(c)
    A=weights(p,q)*weights(u,v)
    if len(u)==1 or quark(u):return A,0
    a,b=sum(energy[j]for j in u),sum(energy[j]for j in v)
    i,j=energy[p[0]],energy[q[0]]
    return A,4*(b/(a+b))**(1 if quark(v)else 2)*(i*j/(i+j)**2)**2
@lru_cache(None)
def angular_series(t):
    # Taylor series at zero; the type 3 center column carries the extra inverse.
    if not t:return ((mp.one,)+(mp.zero,)*4,(mp.zero,)*5)
    with mp.workdps(45):
        ans=[]
        for m in (0,2):
            vals=[]
            for k in range(5):
                def f(phi):
                    c=2*mp.cos(phi)
                    r=min(c,1/c)if t>=4 else 1/max(mp.one,c)
                    return (mp.cos(m*phi)*(((-2 if t==3 else 2)*mp.log(r))**k))/mp.factorial(k)
                vals.append(mp.quad(f,[0,mp.pi/3,mp.pi/2 if t>=4 else mp.pi])/mp.pi)
            ans.append(tuple(vals))
        return tuple(ans)
def tables(z,b,mobius=False):
    @lru_cache(None)
    def I(i,j,k,l,u,v):
        X=i+l*b;Y=j+u*b;Z=k+v*b
        A=3+X+Y;B=3+X+Z
        return z**X*(1-z)**Y*mp.beta(A,B)*mp.hyp2f1(A,A,A+B,z)/2
    @lru_cache(None)
    def tree(m,n,k,q):
        powers=(3-2*k,3-2*n,3-2*m)
        ans=mp.zero
        for t,c in [(1,2),(0,1),(0,-1)]:
            G=[-1,-1,-1]
            G[q]=t
            if not t:G[(q+c)%3]=1
            ans+=I(*G,*powers)*(1 if not t else 2)
        return ans
    @lru_cache(None)
    def B(m,n,i,j):return mp.beta(m+i*2*b,n+j*2*b)
    def pick(c):
        roots=set(c[:3])
        def w(P):return quark(P)+int(bool(roots.intersection(P)))
        def base(p,q):
            a=w(p);d=w(q)
            def f(i,j):return B(a+i,d+j,count(p),count(q))
            if quark(p):return f(0,0)+f(2,0)
            if quark(q):return f(0,0)+f(0,2)
            return 2*(f(0,0)-2*f(1,1)+f(2,2))
        groups=parents(c)
        assert len(set(groups))==3 and sum(quark(g)for g in groups)==2
        q=2-next(i for i,g in enumerate(groups)if not quark(g))
        hard=tree(*map(count,groups),q)
        (p,r),(u,v)=splits(c)
        A=base(p,r)*base(u,v);D=0
        if len(u)==2 and not quark(u):
            D=4*B(w(p)+2,w(r)+2,1,1)*B(w(u),w(v)+(1 if quark(v)else 2),count(u),count(v))
        Y,H=(1,0)if mobius else [mp.polyval(list(reversed(row)),b)for row in angular_series(c[5])]
        return b*b*hard*(A*Y+D*H)*int(c[9])/(int(c[13])*int(c[14]))
    rows=[];keys=[]
    for c in cells(True,False):
        if (c[10]&12)!=12 or c[7]:continue
        if mobius and c[5] and c[6]:continue
        rows.append(pick(tuple(map(int,c))))
        keys.append(list(map(int,c)))
    return keys,rows
def coefficients(z,mobius=False):
    start=time.monotonic()
    keys=None
    def fn(b):
        nonlocal keys
        keys,vals=tables(mp.mpf(str(z)),b,mobius)
        return vals
    a=cauchy(fn)
    print('faces',z,len(keys),a.sum(0),round(time.monotonic()-start,2),flush=True)
    save(('mobfaces_'if mobius else 'faces_')+str(z),dict(z=z,keys=keys,coefficients=a.tolist(),total=a.sum(0).tolist()))
    return a
if __name__=='__main__':
    for z in map(float,sys.argv[1:]or[.5]):coefficients(z)


def closed(z):
    """Sum over the hard directions first, retaining only ordered subchains."""
    from v20np5fa_counter import tree
    def fn(b):
        y=mp.mpf(str(z))
        q=lambda i,j:b*(2*mp.beta(1+i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(1+i*b,2+j*b))
        h=lambda i,j:2*b*(mp.beta(i*b,j*b)-2*mp.beta(1+i*b,1+j*b)+mp.beta(2+i*b,2+j*b))
        Q=q(0,2);J=h(2,2)
        return [Q**2*tree(y,b,0,0,2),2*Q*J*tree(y,b,2,0,0),
                (q(2,2)*Q+q(0,4)*J)*tree(y,b,2,-2,2),h(4,2)*J*tree(y,b,2,2,-2)]
    return cauchy(fn)
def direct_check(z):
    from v20np5fa_kernels import load
    a=closed(z)
    ref=np.array(load('mobfaces_'+str(z))['total'])
    delta=a.sum(0)-ref
    print('direct double check',z,a.sum(0),delta,flush=True)
    assert max(abs(delta)/(1+abs(ref)))<1.e-11
    save('closed_'+str(z),dict(z=z,parts=a.tolist(),total=a.sum(0).tolist(),delta=delta.tolist()))

