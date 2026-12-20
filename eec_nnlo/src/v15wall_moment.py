"""No angular sampling. Toric evaluation of the 2z(1-z) moment of J_D."""
from v15wall import weights,normal,nodes,np,root,json,cols,lru_cache
from itertools import permutations,combinations,product
from scipy.spatial import ConvexHull
from math import gcd
I=np.eye(4,dtype=int);zero=I[0]*0
def triangulate(M):
    rays=set()
    for a in combinations(M,3):
        b=np.array(a)
        v=np.rint([(-1)**i*np.linalg.det(np.delete(b,i,1)) for i in range(4)]).astype(int)
        if not v.any():continue
        if (M@v<=0).all():v=-v
        if (M@v>=0).all():rays.add(tuple(v//gcd(*v)))
    U=np.array(sorted(rays))
    if len(rays)<4 or np.linalg.matrix_rank(U)<4:return
    if len(rays)==4:yield U.T;return
    # star triangulation at first extreme ray
    p=(U.T/U.sum(axis=1)).T
    for face in ConvexHull(p[:,:3]).simplices:
        V=U[[0,*face]].T
        if abs(np.linalg.det(V))>.5:yield V
@lru_cache(None)
def charts():
    result=[]
    # symmetry J,K swaps r,s and HJ,HK contributions
    for ids in permutations(range(3)):
        if ids[1]>ids[2]:continue
        E=np.array([zero,I[0],I[0]+I[1]])[list(ids)]
        for hr,hs in product([0,1],repeat=2):
            r=I[2]*(1-hr);s=I[3]*(1-hs)
            h,j,k=E
            co=np.array([h,j-s,k-r])
            for a,b,c in permutations(range(3)):
                if (co[a]==co[b]).all() or (co[b]==co[c]).all():raise ValueError
                M=np.vstack([I,co[b]-co[a],co[c]-co[b]])
                for V in triangulate(M):
                    result.append((E,hr,hs,V))
    return result
def part(n,E,hr,hs,V):
    h,j,k=E@V;ex,ey,R,S=V
    r=R*(1-hr);s=S*(1-hs)
    b=np.minimum(j,h+s);c=np.minimum(k,h+r);d=np.minimum(b+r,c+s)
    e=np.minimum(h,j);g=np.minimum(h,k)
    den=2*ex+ey+hr*R+hs*S-e-g
    slope=h+j+k+2*(hr*R+hs*S+r+s+b+c-d)
    assert min(den)>=0 and min(slope)>=0
    deg=2+sum(den==0);assert deg<=4
    vals=nodes(n)
    points=[vals.reshape([n+1 if p==i else 1 for p in range(4)]) for i in range(4)]
    @lru_cache(None)
    def mm(key):
        v=1
        for t,p in zip(points,key):
            assert p>=0
            if p:v=v*t**int(p)
        return v
    def m(u):return mm(tuple(u))
    r0=1-m(R)/2 if hr else .5
    s0=1-m(S)/2 if hs else .5
    rt=r0*m(r);st=s0*m(s)
    x=.5 if hr else 1-rt
    y=.5 if hs else 1-st
    a=rt*(1-rt);v=st*(1-st)
    L=m(h)+m(j)+m(k)
    B=m(j-b)+s0*m(h+s-b);C=m(k-c)+r0*m(h+r-c)
    D=r0*m(j+r-d)+s0*m(k+s-d)+r0*s0*m(h+r+s-d)
    U=m(h-e)+m(j-e);T=m(h-g)+m(k-g)
    log=-3*np.log(L)+2*np.log(x*y*r0*s0*B*C/(D*L))
    jac=2*abs(round(np.linalg.det(V)))/(L*U*T)
    if hr:jac=jac/(2*r0)
    if hs:jac=jac/(2*s0)
    H=m(h)/L;J=m(j)/L;K=m(k)/L
    def N(A,B,C):return A*(2*A+B*B+C*C),A*(B+C)**2
    P=[jac];m0=deg+1
    for i in range(1,m0):P.append(P[-1]*log/i)
    for p,q,t in zip(den,slope,range(4)):
        W=weights(n,(int(p),int(q),0))[:m0].reshape([m0]+[n+1 if l==t else 1 for l in range(4)])
        P=[sum(P[k-l]*W[l] for l in range(k+1)) for k in range(m0)]
    out=np.zeros((3,5))
    def add(row,N,P1,P2):
        for i,h0 in enumerate(N):
            for j,b0 in enumerate(P1):
                for l,c0 in enumerate(P2):
                    v=i+j+l
                    if v>deg:continue
                    t=h0*b0*c0
                    for k in range(m0-v):out[row,4-deg+k+v]+=np.sum(t*P[k])
    def Q(a):return 2-3*a,a
    def G(a):return [2*(1-a)**2]
    def F(a):return 2*a-4*a*a,2*a
    add(0,N(H,J,K),Q(a),Q(v))
    add(1,N(K,H,J),G(a),Q(v));add(1,N(J,K,H),G(v),Q(a))
    add(2,N(K,H,J),F(a),Q(v));add(2,N(J,K,H),F(v),Q(a))
    out[2]=np.convolve(out[2],[1,-1,1,-1,1])[:5]
    return out
def evaluate(n):
    val=sum(part(n,*c) for c in charts())
    return np.array([np.convolve(v,normal())[:5] for v in val])
def ref(n):
    from v14wall_sector import compute,grid
    return sum(compute(z,n)[[0,1,3]]*(2*z*v*w) for z,v,w in zip(*grid(n)))
def compare():
    from v14wall_sector import scaled
    low=evaluate(20);hi=evaluate(26)
    print('series',scaled(hi,low),hi,'LO sum',hi[0,0]+hi[1,0],flush=True)
    rows=[]
    for n in (16,24,32):
        a=ref(n)
        print('grid',n,scaled(a,hi),a-hi,flush=True)
        rows.append(dict(n=n,values=a.tolist(),scaled=scaled(a,hi)))
    return dict(colors=['FFF','FFA','FFf'],powers=list(range(-4,1)),variable='u=-epsilon',
            scope='2z(1-z) moment, independent sphere counterterm only',
            charts=len(charts()),n20=low.tolist(),n26=hi.tolist(),change=scaled(low,hi),v14=rows)
if __name__=='__main__':
    (root/'results/v15wall_moment.json').write_text(json.dumps(compare(),indent=1)+'\n')
