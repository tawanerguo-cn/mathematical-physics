"""Apply the direct lower-dimensional audit to additional hard masks 11 and 13."""
from v20jpent_auditi2 import pol,coefficients,shape0,fullterms
from v20jreik_i2_run import *

EXTRA=((3,3,11),(5,13),(5,9,13),(5,12,13))

def terms1(E,det):
    out=defaultdict(R)
    factor=-norm()[0]/(b*(b-1))
    for pw,nu,eta,A,val in fullterms('FAA',E,2,det):
        m,q,p,k,j,i,v,w,d,g=map(int,pw)
        if not g:continue
        assert not eta and A==2 and q==0 and tuple(nu) in [(1,0,0),(0,1,0)]
        assert det!=1
        if det==0:blocks=pol(p,q,m)
        else:blocks=[((y,x,a,t,b,Y,X),z)for ((x,y,a,t,b,X,Y),z)in coefficients(p,m,q)]
        for (ix,iy,l,u,z,lx,ly),coef in blocks:
            sig=(ix+i-int(det==2),iy+j,-1-i-j-k-v-w-d,l+int(nu[1]),z-1,lx,ly,u+v,d,w)
            out[sig]+=factor*coef*val
    return [(tuple((z,t)for z,t in zip((X,Y,S,a,D0,Lx,Ly,X+Y,1+Y,1+X),sig)if t),0,coef)
            for sig,coef in out.items()if coef]

def probe(E,j,reverse):
    order='aXY'if reverse else'aYX'
    # Use the X root when 1-y occurs, Y when 1-r occurs.
    p=1+(X if 13 in E else Y)
    if reverse==(11 in E):
        uextra=[(p,None)];vextra=[]
    else:
        uextra=[];vextra=[(p,None)]
    if E==(5,12,13)and j==2:vextra.append((X if reverse else Ly,None))
    U=Push(shape0(j),order[2],uextra)
    V=Push(U.next,order[1],vextra,endpoint=0)
    T=pack(terms1(E,j),3)
    for op in (FastEuler(U),Taylor(V)):
        T=op.run(T)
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
    t=Integrals([U,V],W).contract(T)
    return {k:s.expand(sum(Gk[i]*t[k-i]for i in range(min(k+7,len(Gk)))))for k in range(-6,2)}

if __name__=='__main__':
    ans={}
    for E in EXTRA:
        V=raws()['FAA',E]
        ratios={}
        for c in COLORS:
            if (c,E)not in raws():continue
            P0=raws()[c,E]
            q=P0.leading_coefficient()/V.leading_coefficient()
            assert P0==V*q
            ratios[c]=s.Rational(str(q))
        ans[tag(E)]={c:{}for c in ratios}
        assert not terms1(E,1)
        for j in (0,2):
            with contextlib.redirect_stdout(io.StringIO()):
                u=probe(E,j,False)
                v=probe(E,j,True)
            assert all(not s.expand(u[k]-v[k])for k in u)
            for c,Q0 in ratios.items():ans[tag(E)][c][j]={k:s.expand(Q0*g)for k,g in u.items()}
            print(E,j,u[-4],u[-3],flush=True)
    write('v20jreik_i2_gram.json',ans)


