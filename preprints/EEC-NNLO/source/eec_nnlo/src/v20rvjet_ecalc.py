"""Remaining two FFf tensor families, both containing the nontrivial eikonal."""
from v20rvjet_eik import *
@lru_cache(None)
def raw03715():
    D=defaultdict(Poly)
    for c,E,m,P in rows():
        if c!='FFf' or m!=(0,3,7,15):continue
        for (core,k,X,Z,A,nu,eta),d,w in lower(E,m,P):
            assert eta==(0,)and nu[0]==0 and Z[:2]==(0,0)
            D[core,X,Z[-1],A,nu[1]+1,nu[2]+1]+=Poly([0]*d+[w])
    return [(key,v)for key,v in D.items() if v]

def coefficients(b):
    W=defaultdict(lambda:C(0))
    H=jacobi(b)
    h=1+b
    for (core,X,w,A,l,m),poly in raw03715():
        a=A-b
        val=a.gamma()*B(1-a,l+m-a)*sum(c*(4+2*b)**i for i,c in enumerate(poly.coeffs()))
        x,y,z=X;p,q,r=core
        assert sum(X)-w==2 and q>=0 and r>=0
        for det in range(3):
            j=int(det!=0)
            L=2+x+y-w+2-j+p
            R=2+z+j+q+r
            if not j:
                for i,t in H(q,r,x+2,4,y+2,4).items():
                    W[(A,l,m,j,z+i,None),L,R]+=val*t
            else:
                xx,yy,qq,rr=(x,y,q,r)if det==1 else (y,x,r,q)
                for i in range(yy+1):
                    for k in range(rr+1):
                        ij=xx+1+i,qq+k
                        B0=B(h+ij[0]+3*b,h+ij[1]-3*b)
                        W[(A,l,m,j,z+1,ij),L,R]+=val*B0*((-1)**(i+k)*comb(yy,i)*comb(rr,k))
    return W
def calc03715(b,N,verbose=False):
    terms=coefficients(b)
    out=defaultdict(lambda:C(0))
    @lru_cache(None)
    def make(K):return double_push(b,*K,N)
    d=half**(N//2)
    t=time.time()
    for i,((K,L,R),weight) in enumerate(terms.items()):
        if float(abs(weight).mid())<1e-40:continue
        F,row=make(K)
        x=R+2*b+3*d;y=L+5*b+7*d
        v=F.left(x,y,N)+F.flip().left(y,x,N)
        z=(row*v)[0,0]
        assert z.is_finite(),(K,L,R)
        out[K[0],K[1],K[2],K[3]]+=weight*z
        if verbose and i%40==0:print('timing',i,len(terms),time.time()-t,make.cache_info(),flush=True)
    g=norm(b)*(1+b).rgamma()
    return {k:v*g for k,v in out.items()}
if __name__=='__main__':
    ctx.prec=280
    for n in (104,142):
        start=time.time();d=calc03715(C('.024'),n,True);print(n,time.time()-start,flush=True)
        for k,z in sorted(d.items()):print(k,z.str(16),flush=True)
        print('total',sum(d.values()).str(22),flush=True)
