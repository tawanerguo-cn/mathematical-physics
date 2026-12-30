"""Additional edge 5 on the 7+12 sector and its J=1 face."""
from v20rb7_twelve import oldterms,project_regular
from v20rb7_twin import *

@lru_cache(None)
def cut_shell(c,powers):
    ring=Ring.get(tuple('dyzaJwWrXq'))
    d,y,z,a,J,w,W,r,x,q=ring.gens()
    A=1+w*a+W*d;B0=1+w*y+W*z
    Q0=1-w*r
    K=w*y*(1-x+x*r)+W*(d+z)*(1-x)+(A-1)*(B0-1)+x*w*W*(a-d)*(y-z)
    K-=x*w*W*(1-J)*((a-d)*(y-z)+r*(-d+y-z))
    if c<2:
        vec=[(1,0,1,1,0,q*(B0 if c==0 else A))]
    else:
        u,v,sgn=(w,W,1)if c==2 else (W,w,-1)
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
                if tuple(t[:3]) != powers:continue
                pa,l,i,k,m,b,u=map(int,t[3:])
                weight=g*(-1)**(n+sum(powers))*prod(factorial(q0)for q0 in powers)/factorial(n)
                assert k>=l
                out.append((j+n,al,e,inv,hp,pa,l,i,k,m,b,u,weight))
            M=cut(M*K)
    return out

def full48(T):
    tab=defaultdict(lambda:defaultdict(Q))
    extra=defaultdict(lambda:defaultdict(Q))
    for idx,e,rows in T:
        assert set(e)<={3,5,7,12,15} and e.count(7)==e.count(12)==1
        for c,n,m,z0,d in rows:
            m=tuple(map(int,m))
            if m[7]>0:
                mm=list(m);mm[7]-=1
                for key,f in oldterms(tuple(k for k in e if k!=12),tuple(mm)):
                    extra[key][idx,colors[c],n]+=f*Q(z0,d)
                continue
            f=e.count(3)-m[0];i0=e.count(5)-m[1]
            powers=m[2],m[4],m[5]
            c0,=[i for i,u in enumerate((3,6,8,9))if m[u]]
            nu=-2*f-i0+sum(powers)+int(c0<2)
            for j,al,ext,inv,hp,pa,l,i,k,M,b0,u,coef in cut_shell(c0,powers):
                v=coef*Q(z0,d)*mult(i0,pa)
                if not v:continue
                I=i0+pa
                if hp<0:
                    # J=1 gives K0=D_R, including the factor D_R^{-I}.
                    spec=(j-f,nu,M+1,i-M-1-I,k,I)
                    tab[spec,(b0-f,u,al,ext,inv,-1)][idx,colors[c],n]+=v
                else:
                    for r in range(k-l+1):
                        spec=(j-f,nu,M+1,i-M-1-I+r,l-1,I)
                        tab[spec,(b0-f,u,al,ext,inv,hp)][idx,colors[c],n]+=v*comb(k-l,r)*(-1)**r
    return {k:{q:v for q,v in w.items()if v}for k,w in tab.items()if any(w.values())},dict(extra)

if __name__=='__main__':
    w,e=full48(inputs((48,)))
    print('weights',len(w),len(e))
    sigs={k for k,s in w if s[-1]>=0}
    print('kernels',len(sigs))
    print('ranges',[(min(x),max(x))for x in zip(*sigs)])
    print('B',min(k[3]+k[4] for k in sigs),max(k[3]+k[4]for k in sigs))
    print('P',min(k[0]-k[5]for k in sigs),max(k[0]-k[5]for k in sigs))

