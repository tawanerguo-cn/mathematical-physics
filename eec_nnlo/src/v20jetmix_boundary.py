"""Boundary at t=0 where either of two recoil fractions may be soft."""
from v20jetind_boundary import s,beta,horizontal,mul,gamma_ratio,N,lru_cache
from v20jetmix_reduce import systems
from v20jetpair_exact import add,zero

@lru_cache(None)
def joint(c,d):
    # R^(cb)(1+R)^((2-c)b) S^(db)(1+S)^((2-d)b) T^(-8b)
    M=s.Matrix([[-c,6],[c,-6]])+d*s.eye(2)
    H=s.Matrix([[0,0],[-c,-2]])+6*s.eye(2)
    C=[s.Matrix([6,c])*v/(6+c)for v in beta(c,6)]
    I=horizontal(M,H,C,d)
    J=[(H.inv()*M*v).applyfunc(s.expand)for v in I]
    def arrange(V):
        a,b=V
        return [a+b,b,a+b,b,(c*a+2*b)/8]
    return [[arrange(i+j),arrange(j)]*2 for i,j in zip(I,J)]

def soft_vector():
    # Tails in S=t w. Integral measures are b*dw/w and b*dw/(1+w).
    M=s.Matrix([[1,0],[1,0]])
    H=s.Matrix([[-1,0],[-1,-2]])
    G=[v[1]for v in horizontal(M,H,[s.ones(2,1)]+[s.zeros(2,1)]*N,1)]
    B=[-v for v in gamma_ratio((1,-1),())]
    return G,B
@lru_cache(None)
def small_R():
    # z=R/t, u=z/(1+z). For U,V the leading column is u^(4b)*(-1,1).
    M=s.Matrix([[1,1],[-3,-3]])/2+4*s.eye(2)
    H=s.Matrix([[3,-1],[3,-1]])/2-2*s.eye(2)
    C=[s.Matrix([-1,1])]+[s.zeros(2,1)]*N
    I=horizontal(M,H,C,4)
    J=[(H.inv()*M*v).applyfunc(s.expand)for v in I]
    Z=[3*v for v in gamma_ratio((1,1),(-1,3))]
    Z1=mul(Z,[-v/2 for v in gamma_ratio((2,-2),())])
    def arrange(Z,v):
        a,c=v
        return [Z,a,c,s.expand(Z-a-c)]
    return [[arrange(0,i+j),[0]*4,arrange(k,j),[0]*4,[0]*4]for i,j,k in zip(I,J,Z1)]

def starts(opp):
    Z=gamma_ratio((1,1),(-1,3))
    H=[2*v for v in gamma_ratio((1,-1),(2,-2))]
    G,B=soft_vector()
    hardR=[(2,0,[3,1,3,-1],Z),(1,1,[0,-1,-1,2],H)]
    hardS=[(1,1,[1,-1 if opp else 1],mul())]
    if opp:hardS.append((2,0,[0,1],beta(1,1)))
    sftS=[(zero,G if opp else zero),(zero,zero),(B,zero if opp else B),(zero,zero)]
    sftR=small_R()
    ans={}
    def put(rho,i,j,l,r,V):
        offset=j*40+i*8+l*2+r
        if rho not in ans:ans[rho]=[s.zeros(160,1)for n in range(N+1)]
        for n,w in enumerate(V):
            if w:ans[rho][n][offset]+=w
    for i in range(5):
        for j in range(4):
            for c,rho,x,L in hardR:
                for d,sig,y,F in hardS:
                    val=mul(L,F,[v[j][i]for v in joint(c,d)])
                    for l in range(4):
                        for r in range(2):
                            if x[l]*y[r]:put(2+rho+sig,i,j,l,r,[x[l]*y[r]*v for v in val])
                if j in (0,2):
                    hr=1 if i in (0,2)else s.Rational(c,c+6)
                    for r in range(2):
                        val=mul(L,beta(c,6),sftS[j][r])
                        for l in range(4):
                            if x[l]:put(4+rho,i,j,l,r,[x[l]*hr*v for v in val])
            if i in (0,2):
                for d,sig,y,F in hardS:
                    hs=1 if j in (0,2)else s.Rational(d,d+6)
                    for l in range(4):
                        val=mul([v[i][l]for v in sftR],F,beta(d,6))
                        for r in range(2):
                            if y[r]:put(4+sig,i,j,l,r,[y[r]*hs*v for v in val])
                if j in (0,2):
                    for l in range(4):
                        for r in range(2):put(6,i,j,l,r,mul([v[i][l]for v in sftR],sftS[j][r]))
    return ans
def boundary(opp):
    A=systems(opp)[2][0]
    ans=starts(opp)
    for rho,C in ans.items():
        for n,v in enumerate(C):
            C[n]=v.applyfunc(s.expand)
            diff=(A*v-rho*v).applyfunc(s.expand)
            assert diff.is_zero_matrix,(opp,rho,n,[(j,w)for j,w in enumerate(diff)if w][:10])
    return ans
if __name__=='__main__':
    import time
    t=time.time()
    for opp in (False,True):
        C=boundary(opp)
        print(opp,list(C),time.time()-t,flush=True)
