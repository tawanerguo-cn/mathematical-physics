"""Independent i2/r Gaussian check, first cancel alpha0+f*alpha1, then X,Y,a."""
from v20jric_dx import *
from v20jpent_seed import start0,endpoint,project,plus

@lru_cache(None)
def separate(n,q,m):
    # Transposed legs 0,2: p' = f, q'=q, f'=p.
    # The contracted loop numerator removed 1+ap', prior to combining factors.
    J=1-n-q-m
    assert J>=0 and m>=0
    out=[]
    for k in range(J+1):
        f=(-1)**(J-k)*comb(J,k)*poch(2,-1)/poch(1-k,-1)
        h0=1-k-m-q
        assert h0>=0
        for r0 in range(min(m,h0)+1):
            # First take the coefficient of mu^m after the k integration.
            g=f*comb(h0,r0)*(-1)**r0*factorial(m)/factorial(m-r0)
            for v in range(m-r0+1):
                for z0 in range(h0-r0+1):
                    w=1-k-r0-z0-v
                    u=g*comb(h0-r0,z0)*comb(m-r0,v)*rf(3*b-q,z0+v)*poch(w,-2)
                    key=(z0,r0,h0-r0-z0,J-k,-w-1,q-v-z0,m-r0-v)
                    if u:out.append((key,u))
    return out
def source2(tag):
    U,V=defaultdict(R),defaultdict(R)
    if tag in ('pr','p0'):
        from v20jpent_rpole import rpole
        data=[(pw,nu,eta,A0,'r' if flag else 0,cf)for pw,nu,eta,A0,flag,cf in rpole(2)]
        tag=tag[1:]
    else:data=last(2,1)
    for pw,nu,eta,A0,flag,cf in data:
        if tag=='0':
            if flag=='z':continue
        elif flag!=tag[:1]:continue
        assert not eta and A0==2
        if tuple(nu)==(1,0,0):U[tuple(pw)]+=cf
        else:
            assert tuple(nu)==(0,1,0)
            p=list(pw);p[2]-=1;V[tuple(p)]+=cf
    assert U.keys()==V.keys() and all(not (x-V[k])for k,x in U.items())
    return U
def weights2(tag):
    # Beta(b-1,b) relative to the regular Gamma(1+b)^2/Gamma(1+2b)
    pre=-norm()[0]/(b*(b-1))
    out=defaultdict(R)
    for pw,val in source2(tag).items():
        m,q,n,k,j,i,v,w,d,g=map(int,pw)
        assert (w,d,g)==(0,0,1)
        for (ix,iy,xy,aa,e,lx,ly),cf in separate(n,q,m):
            for t0 in range(xy+v+1):
                for t1 in range(ly+1):
                    key=(ix+i+t0,iy+j-1+xy+v-t0+t1,-1-i-j-k-v,aa,e,lx,t1)
                    out[key]+=pre*cf*val*comb(xy+v,t0)*comb(ly,t1)
    return [(tuple((z,p)for z,p in zip((X,Y,S,a,D0,Lx,1+a),key)if p),int(tag in ('v','z','r','pr')),v)for key,v in out.items()if v]
def conn2(tag):
    if tag.startswith('p'):tag=tag[1:]
    I=s.eye(2);M=s.Matrix([[0,0],[-4,0]]);N=s.Matrix([[0,0],[0,-4]])
    if tag in ('0','z0'):I=s.eye(1)
    extra={'v':[(X,N),(Y,M),(X+Y,-M-N)],'r':[(X,N),(S,-M-N),(1+Y,M)],'z':[(X,N),(1+X,M)]}
    return [(X,4*I),(Y,I),(S,-8*I),(1+a,-I),(D0,2*I),(Lx,-3*I)]+extra.get(tag,[])
def run(tag='r'):
    U=Push(conn2(tag),'X')
    V=Push(U.next,'Y',endpoint=0,extra=[(Y,None)])
    G=[U,V]
    T=pack(weights2(tag),3)
    print('start',tag,shape(T),flush=True)
    for e in G:
        T=(FastEuler if e is U else Taylor)(e).run(T)
        print(e.name,shape(T),flush=True)
    print('poles',set((str(P[q]))for p,k in T for q,h0 in p if h0<0),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    W=[s.Matrix([int(j==0)]+[0]*(U.n-1))for j in range(len(reg(gamma_key())))]
    W=axis(U,W,order='aYX')
    post,left,right,total=start0(V,W,order='aYX')
    adjL,projectedL=endpoint(V.M[0],left)
    adjR,projectedR=endpoint(total,right)
    assert not any(projectedR)
    for k in range(len(W)):
        plus(post[0][k],adjL[k])
        for w in post:plus(w[k],adjR[k],-1)
    W=project(V,post,projectedL)
    Z=final(G,T,W)
    rr=reg(gamma_key())
    ans={j:s.expand(sum(rr[i]*Z[j-i]for i in range(min(len(rr),7+j))))for j in range(-6,2)}
    (results/f'v20jric_i2{tag}.json').write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf8')
    print('result',tag,ans,flush=True)
    return ans
if __name__=='__main__':
    for tag in sys.argv[1:]or ['r']:run(tag)
