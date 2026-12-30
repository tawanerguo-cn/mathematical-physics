"""Reverse X and Y to audit the exceptional v branch."""
from v20jric_dx import *
from v20jpent_seed import start0,endpoint,project,plus
def rev(tag='v'):
    U=Push(connect(tag),'Y')
    V=Push(U.next,'X',endpoint=0)
    G=[U,V]
    T=pack(rows1(tag),3)
    for e in G:
        op=(FastEuler if e is U else Taylor)(e)
        T=op.run(T)
        print('after',e.name,shape(T),flush=True)
    if not shape(T)[1]:
        from v20jric_lastseven import extend
        extend()
    W=axis(U,ini(tag),order='aXY')
    post,L0,R1,Rsum=start0(V,W,order='aXY')
    print('L R polynomials',V.M[0].minpoly(),Rsum.minpoly(),flush=True)
    addL,unused=endpoint(V.M[0],L0)
    addR,unusedR=endpoint(Rsum,R1)
    assert not any(unusedR)
    for k in range(len(W)):
        plus(post[0][k],addL[k])
        for x in post:plus(x[k],addR[k],-1)
    W=project(V,post,unused)
    t=final(G,T,W)
    R0=reg(gamma_key())
    ans={k:s.expand(sum(R0[i]*t[k-i]for i in range(min(k+7,len(R0)))))for k in range(-6,2)}
    print('result',tag,[str(v)[:75]for v in ans.values()],flush=True)
    (results/('v20jric_dxrev_'+str(tag)+'.json')).write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf8')
    return ans
if __name__=='__main__':rev()
