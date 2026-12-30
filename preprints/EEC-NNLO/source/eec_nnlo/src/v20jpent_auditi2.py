"""Independent Gaussian audit of the inverse-Gram terms in the i=2 pinch."""
from v20jpent_xr import *
from v20jpent_full import fullterms
def pol(p,q,m):
    assert q==0 and m in (0,1)
    J=2-p-q-m
    for k in range(J+1):
        n=2-k-m
        w=(-1)**(J-k)*comb(J,k)*poch(2,-1)/poch(2-k,-1)*poch(n,-2)
        if m:
            yield (0,1,J-k,n-1,-n,0,0),-w*(n-3*b)
            yield (0,0,J-k,n,-n-1,0,1),w*(n-2*b)
        else:yield (0,0,J-k,n,-n,0,0),w
def terms(E,det):
    src=fullterms('FFF',E,2,det)
    out=defaultdict(R)
    form=-norm()[0]/(b*(b-1))
    for pw,nu,eta,A0,val in src:
        m,q,p,k,j,i,v,w,d0,g=map(int,pw)
        if not g:continue
        assert w>=0 and not eta and tuple(nu)in [(1,0,0),(0,1,0)] and A0==2
        if det==0:T=pol(p,q,m)
        if det==1:T=coefficients(p,q,m)
        if det==2:T=[((y,x,h,t,d,Y,X),z)for ((x,y,h,t,d,X,Y),z)in coefficients(p,m,q)]
        for (ix,iy,l,u,z,lx,ly),q0 in T:
            ex=(ix+i-int(det==2),iy+j-int(det==1),-1-i-j-k-v-w-d0,
                l+int(nu[1]),z-1,lx,ly,u+v,d0,w)
            out[ex]+=val*form*q0
    return [(tuple((z,t)for z,t in zip((X,Y,S,a,D0,Lx,Ly,X+Y,1+Y,1+X),ex)if t),0,f)for ex,f in out.items()if f]
def shape0(j):
    I=s.eye(1)
    return [(X,(1 if j==2 else 4)*I),(Y,(1 if j==1 else 4)*I),(S,-8*I),(1+a,-I),(D0,2*I),
            ((X+Y,Lx,Ly)[j],-3*I)]
def direct(E,j,rev=False):
    T=pack(terms(E,j),3)
    order='aXY' if rev else 'aYX'
    extra=[(1+Y,None)]if 11 in E else []
    U=Push(shape0(j),order[2],extra if rev else [])
    V=Push(U.next,order[1],[(Lx if rev else Y,None)]if j==1 else ([] if rev else extra),endpoint=0)
    G=[U,V]
    for e in G:
        op=(FastEuler if e is U else Taylor)(e)
        T=op.run(T)
        print('after',e.name,shape(T),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    Gk=reg(gamma_key())
    W=[s.Matrix([int(k==0)])for k in range(len(Gk))]
    W=axis(U,W,order=order)
    post,L0,R1,Rsum=start0(V,W,order=order)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x0 in post:plus(x0[k],addR[k],-1)
    W=project(V,post,unused)
    t=final(G,T,W)
    ans={k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}
    print('result',j,E,ans[-5],ans[-4],ans[-3],flush=True)
    return ans
def save():
    doc={}
    for j in range(3):
        for E in [(3,11),(3,9,11),(3,10,11),(3,5,10)]:
            if j==1 and E!=(3,5,10):continue
            u=direct(E,j,False)
            v=direct(E,j,True)
            assert all(not s.expand(u[i]-v[i])for i in u)
            doc.setdefault('_'.join(map(str,E)),{})[j]=u
    (results/'v20jpent_auditi2.json').write_text(json.dumps(doc,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':save()
