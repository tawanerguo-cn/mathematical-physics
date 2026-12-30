"""Independent small-z check using moments of the unperturbed simplex.
Expand the polar angle through the first and second powers of cos(theta).
"""
from v20rmv_one import *
def poch(x,j):return prod((lin(x)+k for k in range(j)),start=R(1))
def spin(u,v):
    # For integer powers on the second direction only.
    for k in range(u+v+1):
        if k<u:continue
        scale=(-1)**(k-u)*comb(v,k-u)
        for d in range(k+1):
            # v^k = ((1-2Z)t+Z+2 sqrt(Z(1-Z)t(1-t))cos)^k
            # pair 2d powers of cos and expand the remaining first bracket.
            if 2*d>k:break
            angular=prod((Q(2*j+1,2)/(1+b+j)for j in range(d)),start=R(1))
            base=scale*comb(k,2*d)*4**d*angular
            for j in range(k-2*d+1):
                for l in range(j+1):
                    for r in range(d+1):
                        yield k-d-j+l+r,d+j,d,base*comb(k-2*d,j)*comb(j,l)*(-2)**l*comb(d,r)*(-1)**r
def other(A,limit):
    p,q,r,u,v,w,e=A
    X=add((3,2),p,q,r);Y=add((3,2),p,u,v)
    for d,i,j,coef in spin(u[0],v[0]):
        if p[0]+d>limit:continue
        wt,t=B(add(q,(i+1,1)),add(r,(j+1,1)))
        M=add(w,(1+d,1))
        # Z=z*m/((1-z*x)*(1-z*y))
        D=add((d,0),(-q[0]-r[0],-q[1]-r[1]))
        for h in range(limit+1-p[0]-d):
            weight=coef*wt*poch(D,h)/factorial(h)
            # Keep (1-y)^e inside while expanding the three masses.
            for j2 in range(limit+1-p[0]-d-h):
                d0=add((d-u[0]-v[0],0))
                pre=weight*poch(d0,j2)/factorial(j2)
                if not pre:continue
                for a1 in range(limit+1-p[0]-d-h-j2):
                    # m^(M-1)=(1-x-y+zxy)^(M-1). Derivatives can be
                    # taken at a sufficiently positive independent M first.
                    x1=add(X,(j2+a1,0));y1=add(Y,(h+a1,0))
                    m1=add(M,(-a1,0))
                    ht,gt=B(x1,m1)
                    kt,gv=B(y1,add(x1,m1,e))
                    val=pre*ht*kt*poch((1-M[0],-M[1]),a1)*(-1)**a1/factorial(a1)
                    for j3 in range(limit+1-p[0]-d-h-j2-a1):
                        v0=val*poch((0,-1),j3)/factorial(j3)
                        yield p[0]+d+h+j2+a1+j3,combine(t,gt,gv),v0
def verify(groups,limit):
    nrows=Counter()
    for g in groups:
        T,_,_=expand(g,limit)
        for (c,A,l),v in loop_rows(g).items():
            m=1+A[0][1]
            a,t=normarg(l)
            for n,k,w in other(A,limit):
                key=c,m,n,combine(t,k)
                T[key]=T.get(key,R())-v*w*a
            nrows[g]+=1
        mismatch={k:v for k,v in T.items()if v}
        print(g,'terms',nrows[g],'mismatch',len(mismatch),flush=True)
        assert not mismatch,list(mismatch.items())[:3]
    return dict(groups=groups,raw=len(groups),terms=sum(nrows.values()),limit=limit,mismatches=0)
if __name__=='__main__':
    test=verify([6,85,82,84,109,170,175,442,982],2)
    (results/'v20rmv_onecheck.json').write_text(json.dumps(test,indent=1)+'\n',encoding='utf8')
