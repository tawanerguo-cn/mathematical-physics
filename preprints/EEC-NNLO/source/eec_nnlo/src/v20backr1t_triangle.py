"""Three-mass triangle. X or Y endpoint Mellin residues and UV interior term."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_eval import *
from v20backm1rv_core import euler
tripath=results/'v20backr1t_triangle.jsonl.gz'
@cache
def fp(i,j):
    if i<0 and j<0:return fp(i+1,j)+fp(i,j+1)
    if i<0:
        return sum((Q((-1)**k*comb(j,k),i+k+1) for k in range(j+1)if i+k+1),Q(0))
    if j<0:return fp(j,i)
    return Q(factorial(i)*factorial(j),factorial(i+j+1))
def interior(L,u,M,p,W):
    if L>0:return Q(0)
    i,j,k=u
    h=-L
    a,d=mass(M[1]),mass(M[2]^M[1])
    den=factorial(i+j+k+2+2*h)
    out=Q(0)
    for l in range(h+1):
        for m in range(h+1-l):
            n=h-l-m
            g0=Q((-1)**(h+1)*factorial(i+l+n)*factorial(j+l+m)*factorial(k+m+n),
                    2*den*factorial(l)*factorial(m)*factorial(n))
            X,Y,A,D=(t+l*x0+m*y0 for t,x0,y0 in zip(p,a,d))
            for (vx,vy,r),c in W.terms():
                if not r:out+=c*g0*fp(X+int(vx),A)*fp(Y+int(vy),D)
    return out
@cache
def mb(L,u,n,d,soft):
    i,j,k=u
    h=n+(i+1-L if soft else 0)
    pref=R(Q((-1)**n,factorial(n)*factorial(d)))/poch(i+j+k+3-2*L,2)
    out={}
    if soft:
        pref*=poch(-h,-1)*poch(L+h+d,0)*poch(j+k+2-L+h,2)
        for (idx,r,s),v in euler((1,1,0),(j+h+d,k+h,-L-h-d)).items():
            join(out,(idx,1,0),(0,h+r,0,d+s),series(pref*v))
    else:
        pref*=poch(L+h+d,-1)*poch(i+1-L-h,1)*poch(j+k+2-L+h,1)
        for w,p,sector0 in sector(L+h+d,(j+h+d,k+h),(0,1),3):
            a=add((0,h,0,d),p)
            join(out,(0,0,w[3]),a,sum((W*series(pref*v)for W,v in sector0),Z.constant(0)))
    return tuple((k,p,P)for k,(p,P)in out.items())
def slices(P,xi,yi,top):
    # x and y in Z are the local variables even after rotation.
    U=[None,None,None,None]
    U[xi]=x;U[xi^2]=1-x;U[yi]=y;U[yi^2]=1-y
    data=defaultdict(dict)
    for (j,k,v),w in P.compose(U[0],U[1],g).terms():
        if j<=top:data[int(j)][0,int(k),int(v)]=w
    return ((k,Z.from_dict(t))for k,t in data.items())
def tri(path=ibppath):
    out={};uv=defaultdict(Q);tm=time.monotonic()
    for _,c,_,M,L,p,V in iter_raw(path):
        if direction(M) is None:continue
        assert len(M)==3 and M[2]==15
        A0,D0=mass(M[1]),mass(M[1]^M[2])
        for u0,P0 in each(V):
            uv[c]+=interior(L,u0,M,p,P0)
            for xi,ex in enumerate(p):
                if ex>=0:continue
                top=-1-ex
                u=u0[::-1]if A0[xi]else u0
                S=A0 if A0[xi]else D0
                yi=next(j for j,v in enumerate(S)if v and j!=xi)
                sh=(0,p[yi],0,p[yi^2])
                for t,W in slices(P0,xi,yi,top):
                    for soft in (0,1):
                        avail=top-t-soft*(u[0]+1-L)
                        for n in range(avail+1):
                            for d in range(avail-n+1):
                                q=avail-n-d
                                for (idx,sy,sd),a,T in mb(L,u,n,d,soft):
                                    key=(c,xi,yi,soft,idx,sy,sd,p[xi^2],q)
                                    join(out,key,add(sh,a),T*W)
        print('tri',c,M,L,p,len(V),len(out),mb.cache_info(),round(time.monotonic()-tm,2),usage(),flush=True)
    active=0
    for key,(p,V)in sorted(out.items()):
        p,V=trim(p,cut(V))
        if not V:continue
        active+=len(V)
        yield [key,p,[[list(map(int,j)),str(w)]for j,w in V.terms()]]
    yield ['uv',None,[[c,str(q)]for c,q in sorted(uv.items())if q]]
    print('triangle',active,dict(uv),usage(),flush=True)
def tridata(path=tripath):
    nodes=[];uv={}
    with gzip.open(path,'rt',encoding='utf8')as stream:
        for line in stream:
            key,p,table=json.loads(line)
            if key=='uv':
                uv={c:sp.Rational(q)for c,q in table};continue
            V=Z.from_dict({tuple(j):Q(w)for j,w in table})
            nodes.append((tuple(key),tuple(p),byxy(V)))
    return nodes,uv
if __name__=='__main__':save_lines(tripath,tri())
