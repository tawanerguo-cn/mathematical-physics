"""Independent SU(N) generator contraction, rational trace and CDR orbit checks."""
from idt5_cdr import *
from abrr_tree import spin
import sympy as sy
@lru_cache(None)
def colors(n):
    T=[]
    for i,j in combinations(range(n),2):
        x=np.zeros((n,n),complex);x[i,j]=.5;x[j,i]=.5;T.append(x)
        x=np.zeros((n,n),complex);x[i,j]=-.5j;x[j,i]=.5j;T.append(x)
    for i in range(1,n):
        T.append(np.diag([1]*i+[-i]+[0]*(n-i-1))/np.sqrt(2*i*(i+1)))
    T=np.array(T)
    assert np.allclose(np.einsum('aij,bji->ab',T,T),.5*np.eye(n*n-1))
    LR=np.einsum('aij,bjk->abik',T,T)
    M=(LR+LR.transpose(1,0,2,3))/2
    P=np.einsum('abij,bkl->aijkl',M,T)
    S=np.einsum('bij,abkl->aijkl',T,M)
    W=np.einsum('abij,bkl->aijkl',LR-LR.transpose(1,0,2,3),T)
    return np.array([P,S,W])
def direct(p,n):
    C=colors(n)
    def amp(o):
        g=C.transpose(0,1,*[2+int(i) for i in np.argsort(o[:4])]).reshape(3,-1)
        P,S,A,B=currents(p,o)
        return g,np.array([P,S,(A-B)/2])
    v=[amp(o) for o in [tuple(range(5)),V,X,(2,1,0,3,4)]]
    out=0
    for g,a in v[:2]:
        for h,b in v[2:]:
            out+=np.sum((g@h.conj().T)*(a@b.conj().T)).real
    return -out/(2*n*32)
def norm(x):return np.max(np.abs(x))
def spincheck(p):
    a=np.array(evaluate(inv(p)))
    b=overlaps(p)
    d=rr(p)
    g=currents(p)
    ans=dict(pair=norm(a-b)/max(1,norm(a)),photon=norm(currents(p,photon=[sum(p)]))/norm(g),
             gluon=norm(currents(p,gluon=[p[4]]))/norm(g),rr=d.tolist(),unsym=sig(p).tolist())
    for n in [2,3,5]:
        f=(n*n-1)/(2*n)
        mat=np.array([f**3,f*f*n,f*n*n])
        num=direct(p,n)
        ans['Nc%d'%n]=abs(num-mat@d)/max(1,abs(num),norm(mat*d))
    return ans
def save():
    start=time.time()
    rng=np.random.default_rng(8056)
    d=dict(archive=ARCH,members=SHA,source={n:dict(start=k['start'],assignments=k['n']) for n,k in source().items()},
           order=NAMES,spin=[],exact=[],cdr=[])
    for i in range(14):
        p=event(rng)
        t=spincheck(p)
        d['spin'].append(dict(p=p.tolist(),**t))
    print('spin', {key:max(a[key] for a in d['spin']) for key in ['pair','photon','gluon','Nc2','Nc3','Nc5']},flush=True)
    for i in range(10):
        p=integer_event(31+i)
        s=exact_inv(p)
        z=raw(p)
        assert z==evaluate(s)
        d['exact'].append(dict(p=p.tolist(),s=s,entries=z))
    print('exact 4D',len(d['exact']),time.time()-start,flush=True)
    for base,seed in [(4,31),(5,9871),(5,338)]:
        p=(integer_event if base==4 else rank5)(seed)
        s=[Fraction(2*dotn(a,b),dotn(sum(p),sum(p))) for a,b in combinations(p,2)]
        z=polynomial(p)
        assert all(at(z,4,base)==evaluate(s))
        if seed!=338:
            direct=polynomial(p,True)
            assert all(at(direct,base+1,base)==at(z,base+1,base))
        e=sy.Symbol('eps')
        eps=[str(sy.expand(k)) for k in at(z,4-2*e,base)]
        d['cdr'].append(dict(base=base,p=p.tolist(),s=s,falling_coeffs=z.tolist(),eps=eps,check_D4=True,check_higher=seed!=338))
        print('CDR',base,seed,time.time()-start,flush=True)
    # Same physical event embedded in either base. Five dimensions of
    # evaluation suffice to compare all coefficients of the degree <=4 polynomial.
    p=integer_event(31)
    z4=np.array(d['cdr'][0]['falling_coeffs'],dtype=object)
    z5=polynomial(np.column_stack([p,np.zeros(len(p),dtype=int)]))
    for dim in [4,5,6,7,8]:assert all(at(z4,dim,4)==at(z5,dim,5))
    d['embedded']=dict(base5_coeff=z5.tolist(),check_dims=[4,5,6,7,8])
    print('same momenta in bases 4 and 5, all coefficients equal',time.time()-start,flush=True)
    (ROOT/'results/idt5_check.json').write_text(json.dumps(d,default=str,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':save()
