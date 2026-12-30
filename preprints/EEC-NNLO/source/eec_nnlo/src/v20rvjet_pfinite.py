"""Euler reduction on the sole resonant corner, retaining the local term."""
from v20rvjet_pcontact import *
@lru_cache(None)
def correction(E,i,n):
    x=mat(contact());V=E.M[1][i]
    c=Q(-1,n+1)
    W=defaultdict(lambda:[Q(0)]*NQ)
    for j in range(1,NQ):
        x=x*c
        for k,row in enumerate(x.tolist()):
            if row[0]:W[k][j]=row[0]
        x=V*x
    return {k:Series(v,prec=NQ)for k,v in W.items()}
def reg_grouped(stage,E,X,verbose=True):
    # Bucket by decreasing distance from simple poles; the leading term
    # on the diagonal is solved once for all outer coefficients.
    t=time.time()
    work=defaultdict(dict)
    for (p,k,G),x in X.items():
        if not x.length():continue
        if stage==1:
            a,c,v,w=p[2:];sg=sign(c+v);mul=(p[0]+v,p[1],w)
            P=p[2:]if len(E.Z)==4 else p[2:5]
            assert len(E.Z)==4 or w==0
        else:
            P=p;mul=();sg=sign(p[1]+p[2])*Q(2)**p[2]
        for (i,n,u),g in parts(stage,P).items():
            addterm(work[i,n],(add(mul,u),k,G),x*(sg*g))
    if verbose:print('partial',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    if stage==1:
        for key,A in work.items():work[key]=compact(A,2)
    if verbose:print('kept',stage,sum(map(len,work.values())),time.time()-t,flush=True)
    out={}
    d=E.M[stage][0].nrows()
    while work:
        i,n=max(work,key=lambda q:abs(q[1]+1))
        T=work.pop((i,n))
        if n==-1:
            for (p,k,G),x in T.items():
                if x.length():addterm(out,(p,k+i*d,G),x)
            continue
        # One IBP step. Solve (n+1+bR) in a truncated series.
        coeff=E.coeff(stage,i,n)
        assert i or n>=0
        if n < -1:
            P0=correction(E,i,n)
            if i==1:c0,x0=-1,(0,0,0)
            if i==2:c0,x0=-1,(-1,0,0)
            if i==3:c0,x0=1,(1,0,-1)
            for (p,k,G),x in T.items():
                if k in P0 and x.length():
                    addterm(out,(add(p,times(x0,n+1)),128,G),x*P0[k]*Q(c0)**(n+1))
        pair={}
        for (p,k,G),x in T.items():
            if not x.length():continue
            for l,j,c in coeff[k]:
                addterm(pair,(p,l,j,G),x*c)
        for (p,l,k,G),x in pair.items():
            if not x.length():continue
            V=[0]*len(E.M[stage]);V[i]=n+1;V[l]=-1
            for (h,m,r),g in parts(stage,tuple(V)).items():
                if h==i and m==n:continue
                assert abs(m+1)<abs(n+1)
                addterm(work[h,m],(add(p,r),k,G),x*g)
    if stage==1:out=compact(out,2)
    if verbose:print('out',stage,summary(out),round(time.time()-t,2),flush=True)
    return out


def regulate():
    i,j=0,1
    E=PEuler(i,j)
    h,l,n=dimensions(i,j)
    T=compact(raw_weight(i,j),0)
    print(i,j,'input',summary(T),flush=True)
    S={}
    for (p,k,g),x in T.items():
        for (key,y),v in E.reduce(p[6:],k//l).items():
            addterm(S,(add((*p[:6],0),y),l*key+k%l,g),x*v)
    W=compact(S,1)
    print('post w',summary(W),flush=True)
    U,H,P,Q1=contact_matrices()
    Y=reg_grouped(1,E,W)
    A={}
    D=defaultdict(lambda:ss(0))
    R0=contact()
    for (p,k,g),v in Y.items():
        if not v.length():continue
        if k<32 and R0[k]:D[p,g]+=Q(str(R0[k]))*v
        if k<96:addterm(A,(p,k,g),v)
        elif k<128:
            for j,z in enumerate(Q1[k,:]):
                if z:addterm(A,(p,j,g),v*Q(str(z)))
        else:
            assert k==128
            addterm(A,(p,Q1.cols,g),v)
    assert all(not v.length()for v in D.values()),('uncancelled regulator',len(D))
    E.M[2]=tuple(map(mat,H))
    Z=grouped(2,E,A)
    E.clear()
    stash('pcreg',1,Z)
def calc():
    if not path('pcreg',1).exists():regulate()
    H,V=fp_init()
    M=tuple(map(mat,H));d=M[0].nrows()
    A,C=inv(M[0]);B,D=inv(M[1])
    K=[]
    for lev in range(7):
        K.append(level_h((M,d,A,C,B,D,V),lev))
        print('level',lev,flush=True)
    f=compute('pcreg',1,K)
    print(f,flush=True)
    (results/'v20rvjet_pc0_1.json').write_text(json.dumps(f,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':calc()

