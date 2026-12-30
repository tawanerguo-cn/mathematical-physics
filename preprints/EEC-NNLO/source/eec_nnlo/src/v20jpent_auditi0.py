"""Direct bubble reduction for i=0 of the FFF mask-11 pentagons."""
from v20jpent_xr import *
from v20jpent_full import fullterms
from v20rvjet_rat import beta
def rows0(E):
    n,G=norm()
    c,g=gamma(((1,1),(1,-2),(0,1),(0,2)),((0,3),))
    a0=combine(G,g,beta((1,1),(1,1))[1])
    T=[]
    for det in range(3):
        for pw,nu,eta,A0,val in fullterms('FFF',E,0,det):
            m,z,p,i,j,k,u,w,d0,gram=map(int,pw)
            assert not z and not eta and u>=0 and not w and d0==-1
            if gram:
                assert A0==2 and m>=0 and 2-m-p>=0 and det!=1
                continue
            assert A0==1 and (m,p)==(-1,0) and not u and i+j+k==3
            if det!=1:continue
            n0,l,t=map(int,nu)
            assert not n0
            cg,GG=beta((l,1),(t,1))
            assert combine(G,g,GG)==a0
            for m0 in range(l+1):
                q0=n*c*cg*val*comb(l,m0)*(-1)**m0
                for z0 in range(m0+1):
                    h=q0*(-1)**z0/(b+m0-z0-int(z0!=m0))
                    seq=((a,k+1+z0-int(z0==m0)),(Y,i+1),(1+Y,-1),(1+a+Y,-5))
                    T.append((tuple((x,y)for x,y in seq if y),int(z0==m0),h))
    return T,a0
def direct0(E):
    I=s.eye(2)
    op=Push([(Y,2*I),(a,s.diag(3,4)),(1+a,s.Matrix([[0,0],[-1,0]])),(1+a+Y,-8*I)],'Y',[(1+Y,None)])
    rows,K=rows0(E)
    T=FastEuler(op).run(pack(rows,4))
    H=reg(gamma(((1,1),(1,-1)))[1])
    W=axis(op,[s.Matrix([int(i==0),z])for i,z in enumerate(H)],order='aY')
    c=final([op],T,W)
    R0=reg(K)
    return {k:s.expand(sum(R0[i]*c[k-i]for i in range(min(k+7,len(R0)))))for k in range(-6,2)}
def report():
    data={}
    for E in [(3,11),(3,9,11),(3,10,11)]:
        t=direct0(E)
        pref='_'.join(map(str,E))
        old=json.loads((results/f'v20jpent_FFF_{pref}_cut0kum.json').read_text(encoding='utf8'))
        diff={k:s.expand(t[k]-s.sympify(old.get(str(k),'0')))for k in t}
        print('difference',E,diff)
        data[pref]=dict(direct=t,direct_minus_old=diff)
    (results/'v20jpent_auditi0.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':report()

