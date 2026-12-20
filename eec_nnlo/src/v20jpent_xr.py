"""Independent transverse and Gaussian audit of detector 02 cut 2 in the H4(r)-1 sector."""
from v20jric_dx import *
from v20jpent_rpole import rpole
from v20jpent_seed import start0,endpoint,project,plus
def generate(tag,alt):
    src=rpole(2) if alt else last(2,1)
    out=defaultdict(R)
    form=-norm()[0]*2/(b*(4*b-2))*(2*b-1)/(b-1)
    for pw,nu,eta,A0,hf,val in src:
        if tag and hf not in ((1,'r') if tag==1 else ('v',) if tag==2 else ('z',)):continue
        m,q,p,k,j,i,v,w,d0,g=map(int,pw)
        assert (w,d0,g)==(0,0,1) and not eta and tuple(nu)in [(1,0,0),(0,1,0)] and A0==2
        for (ix,iy,l,u,z,lx,ly),q0 in coefficients(p,q,m):
            for m1 in range(u+v+1):
                for m2 in range(ly+1):
                    ex=(ix+i+m1,iy+j-1+u+v-m1+m2,-1-i-j-k-v,l+int(nu[1]),z-1,lx,m2)
                    out[ex]+=val*form*q0*comb(u+v,m1)*comb(ly,m2)
    T=[]
    for ex,cf in out.items():
        if cf:
            seq=tuple((z,t)for z,t in zip((X,Y,S,a,D0,Lx,1+a),ex)if t)
            T.append((seq,int(bool(tag)),cf))
    return T
def system2(tag):
    I=s.eye(2 if tag else 1)
    T=[(X,4*I),(Y,I),(S,-8*I),(1+a,-I),(D0,2*I),(Lx,-3*I)]
    if tag:
        m0=s.Matrix([[0,0],[0,-4]]);m1=s.Matrix([[0,0],[-4,0]])
        T.append((X,m0))
        if tag==1:T.extend([(1+Y,m1),(S,-m0-m1)])
        if tag==2:T.extend([(Y,m1),(X+Y,-m0-m1)])
        if tag==3:T.append((1+X,m1))
    return T
def solve(tag=1,alt=False,rev=False):
    order='aXY' if rev else 'aYX'
    U=Push(system2(tag),order[2])
    V=Push(U.next,order[1],[(Lx if rev else Y,None)],endpoint=0)
    G=[U,V]
    T=pack(generate(tag,alt),3)
    print('start',tag,shape(T),flush=True)
    for e in G:
        op=(FastEuler if e is U else Taylor)(e)
        T=op.run(T)
        print('after',e.name,shape(T),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    Gk=reg(gamma_key())
    W=[s.Matrix([int(k==0)]+[0]*int(bool(tag)))for k in range(len(Gk))]
    if tag==2 and rev:
        for k in range(2,len(W)):W[k][1]=-(-4)**k*s.zeta(k)
    W=axis(U,W,order=order)
    post,L0,R1,Rsum=start0(V,W,order=order)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x in post:plus(x[k],addR[k],-1)
    W=project(V,post,unused)
    t=final(G,T,W)
    ans={k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}
    print('result',tag,ans,flush=True)
    (results/f'v20jpent_xr{tag}_{int(alt)}_{int(rev)}.json').write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf8')
    return ans
if __name__=='__main__':
    if 'all' in sys.argv:
        for alt in (False,True):
            for tag in range(2 if alt else 4):
                A=solve(tag,alt,False)
                B=solve(tag,alt,True)
                assert all(not s.expand(A[i]-B[i])for i in A)
    else:solve(int(sys.argv[1])if len(sys.argv)>1 else 1,'alt'in sys.argv,'rev'in sys.argv)

