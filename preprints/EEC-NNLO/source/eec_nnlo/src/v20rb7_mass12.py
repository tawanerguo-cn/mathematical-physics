"""Single mask 7, mask 12 and otherwise only mask 3: radial product after a beta split."""
from v20rb7_twin import *

@lru_cache(None)
def shell(c,powers):
    ring=Ring.get(tuple('adyzJwWrXq'))
    a,d,y,z,J,w,W,r,x,q=ring.gens()
    # r=wU/(1+wU); U/(1+wU)=r/w, hence introduce R=r/w in the polynomial.
    A=1+w*a+W*d;B0=1+w*y+W*z
    Q0=1-w*r
    K=(w*a+w*y)*(1-x+x*r)+W*(d+z)*(1-x)+(A-1)*(B0-1)+x*w*W*(a-d)*(y-z)
    K-=x*w*W*(1-J)*((a-d)*(y-z)+r*(a-d+y-z))
    if c<2:
        vec=[(1,0,1,1,0,q*(B0 if c==0 else A))]
    else:
        u,v,sgn=(w,W,1)if c==2 else (W,w,-1)
        # Partial integration in 1-J cancels the determinant derivative.
        vec=[(0,0,0,0,1,u),(0,0,1,0,-1,v*q),
             (1,1,1,0,0,-u*((A-q*Q0)*(B0-q*Q0)+sgn*v*q*J*
                       ((A-q*Q0)*(r+y-z)+(B0-q*Q0)*(r+a-d))))]
    def cut(P):
        return ring.from_dict({p:v0 for p,v0 in P.terms()if all(u<=v for u,v in zip(p,powers))})
    K=cut(K)
    out=[]
    for j,al,e,inv,hp,poly in vec:
        M=cut(poly)
        for n in range(sum(powers)+1):
            if not M:break
            for t,g in M.terms():
                if tuple(t[:4])!=powers:continue
                l,i,k,m,b,u=map(int,t[4:])
                weight=g*(-1)**(n+sum(powers))*prod(factorial(q0)for q0 in powers)/factorial(n)
                assert k>=l
                out.append((j+n,al,e,inv,hp,l,i,k,m,b,u,weight))
            M=cut(M*K)
    return out

def compile12(T):
    tab=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        assert set(e)<={3,7,12,15} and e.count(7)==e.count(12)==1
        for c,n,m,z0,d in rows:
            m=tuple(map(int,m))
            if m[7]>0:continue
            f=e.count(3)-m[0]
            powers=m[1],m[2],m[4],m[5]
            c0,=[i for i,u in enumerate((3,6,8,9))if m[u]]
            nu=-2*f+sum(powers)+int(c0<2)
            for j,al,ext,inv,hp,l,i,k,M,b0,u,coef in shell(c0,powers):
                if hp<0:
                    spec=(j-f,nu,M+1,i-M-1,k,None)
                    tab[spec,(b0-f,u,al,ext,inv,0)][idx,colors[c],n]+=coef*Q(z0,d)
                else:
                    for r in range(k-l+1):
                        spec=(j-f,nu,M+1,i-M-1+r,l,'Y')
                        tab[spec,(b0-f,u,al,ext,inv,hp)][idx,colors[c],n]+=coef*Q(z0,d)*comb(k-l,r)*(-1)**r
    return {k:{q:v for q,v in w.items()if v}for k,w in tab.items()if any(w.values())}

if __name__=='__main__':
    T=inputs((10,133))
    w=compile12(T)
    print('weights',len(w))
    print('kernels',len({k[0]for k in w}))
    print('ranges',[(min(x),max(x))for x in zip(*(k[:-1] for k,y in w if k[-1]))])
    print('j',Counter((k[2],k[3]+k[4])for k,s in w if k[-1]))
