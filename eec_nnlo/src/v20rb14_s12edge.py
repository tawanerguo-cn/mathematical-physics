"""Mask 361. Reduce the positive g pole before either divided-difference endpoint."""
from v20rb14_s12run import *
from v20rb14_w import project

@cache
def shell5(i,powers):
    R=Ring.get(tuple('dyzaJwWULqO'))
    d,y,z,a,J,w,W,U,L0,q,O=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    K=W*d*(L0+w*U)+(w*y+W*z)*(A-x)+x*w*W*J*((U+a-d)*(U+y-z)-(U+a)*U)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,-1,v*q),
             (1,1,1,0,0,-u*((A-q)*(B-q)+sgn*v*q*J*((U+a-d)*(B-q)+(U+y-z)*(A-q))))]
    def cut(P):return R.from_dict({k:v for k,v in P.terms()if all(i<=j for i,j in zip(k,powers))})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(sum(powers)+1):
            if not p:break
            for m,v in p.terms():
                if tuple(m[:3])!=powers:continue
                pa,c,pw,pW,pU,pL,pq,b=map(int,m[3:])
                f=v*(-1)**(n+sum(powers))*prod(factorial(k)for k in powers)/factorial(n)
                out.append((j+n,al,ext,inv,hp,pa,pw,pW,pU,pL,pq,c,b,f))
            p=cut(p*K)
    return out

def table5(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        assert idx==361
        for col,n0,mm,p0,d0 in tr:
            m=list(map(int,mm))
            wt=Q(p0,d0)
            if m[7]>0:
                m[7]-=1
                for (sig,t,u),v in terms14(tuple(i for i in e if i!=12),tuple(m)):
                    out[(2,*sig),t,u][idx,colors[col],n0]+=wt*v
                continue
            f=e.count(3)-m[0];i0=e.count(5)-m[1]
            powers=m[2],m[4],m[5]
            assert f+i0+2==sum(powers)
            k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
            for j,al,s,inv,hp,pa,pw,pW,pU,pL,pq,c,i,fac in shell5(k,powers):
                fac*=mult(i0,pa)
                if not fac:continue
                I=i0+pa
                p=j-f-I;n=pU+1;a=pw-n-I;b=pW
                z=(-f,pL+n-p-I,pq,al,s,inv)
                if hp<0:
                    sig=2,p,p+I,n,a,b,p+c-i
                    out[sig,z,(0,0,0)][idx,colors[col],n0]+=wt*fac
                else:
                    for l in range(1,i+2):
                        v=wt*fac*Q(factorial(i),factorial(i-l+1))
                        for mode,sgn in enumerate((1,-1)):
                            sig=mode,p-l,n,a,b,c-1-mode*(i-l+1),l,I
                            out[sig,z,(hp,0,0)][idx,colors[col],n0]+=v*sgn
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}

def prepare5(T,verbose=True):
    st=time.monotonic()
    tag,off,j0,raw=prepare_raw(T,table5)
    terms14.cache_clear()
    shell5.cache_clear()
    Y=defaultdict(zero);E=defaultdict(zero)
    p0=min(q[1]for q in raw if q[0]<2)
    p1=max(q[1]+max(q[7],0)+(q[6]-1 if q[0]==0 and q[7]>0 else 0)for q in raw if q[0]<2)
    def rp(q,p):return H(2,q+1,p-q)
    den=rp(p0,p1)
    for q,v in raw.items():
        if q[0]==2:E[q]+=v*den
        else:Y[q]+=v*rp(p0,q[1])
    Y=defaultdict(zero,clean(Y))
    if verbose:print('positive g poles',len(Y),[(min(z),max(z))for z in zip(*Y)],time.monotonic()-st,flush=True)
    for I in range(max(q[-1]for q in Y),0,-1):
        # K1=(f/y)g+(1-1/y)Q. Finish the same I at every lower power of Q.
        for j in range(max((q[-2]for q in Y if q[-1]==I),default=0),0,-1):
            for q in list(Y):
                if q[-1]!=I or q[-2]!=j:continue
                m,p,n,a,b,d,j,_=q
                v=Y.pop(q)
                Y[m,p+1,n,a,b,d-1,j,I-1]+=v
                Y[m,p+1,n+1,a,b,d,j,I-1]+=v*l
                if m==0:
                    Y[m,p+1,n,a,b,d,j-1,I]+=v
                    Y[m,p+1,n,a,b,d-1,j-1,I]-=v
    for (m,p,n,a,b,d,j,i),v in Y.items():
        assert p<=p1
        v=v*rp(p,p1)
        if i>0:
            assert not m and j==0 and b>d
            for t in range(b-d):
                E[3,p,n,a+t,d,i]+=v*((-1)**t*comb(b-d-1,t))
        else:
            for z in range(1-i):
                for t in range(z+1):
                    E[m,p,n+z,a-t,b+t,d+t,j]+=v*(xx**t*comb(-i,z)*comb(z,t))
    E=clean(E)
    if verbose:print('expanded',len(E),time.monotonic()-st,flush=True)
    return (p0,p1),(tag,off,j0,E)

def compile5(T,verbose=True):
    shift,rows=prepare5(T,verbose)
    return shift,compile12(T,verbose,False,rows)
def transfer5(h,T,N,angles=('0.5',),shift=None,debug=False):
    (p0,p1),tab=T
    R=transfer12(h,tab,N,angles,shift,debug,project)
    for key,v in R.items():
        for ang in v:v[ang]/=mult(2*h+1+p0,p1-p0)
    return R
if __name__=='__main__':
    import sys
    codes=[int(c)for c in sys.argv[1:]if c.isdigit()]or[4]
    T=[(i,e,[r for r in s if r[0]in codes])for i,e,s in data_extra((361,))]
    tab=compile5(T)
    if 'probe' in sys.argv:
        h0=C('1.043');ref=evaluate(collect(T),h0-1,142)
        V=transfer5(h0,tab,182,('0.5','M1'),'1e-11',True)
        for k,r in V.items():print(k,r['0.5'].str(16),(r['M1']/ref[k][1]-1).str(9))

