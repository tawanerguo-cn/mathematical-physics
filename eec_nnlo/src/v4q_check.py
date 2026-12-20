"""Exact local UV projection, explicit gamma matrices, SU(N) color and Ward checks."""
from collections import defaultdict, Counter
import json,gzip
from functools import lru_cache
from itertools import product,combinations
import numpy as np
from v4q_kernel import (ROOT,TARGET,R,fmpq,zero,one,E,PH,H,G,T,D,s,tree,traces,spin,
                        diagrams,reduced,weights,Diagram,ORDERS,edges,add,dot)

def momentum(mask):
    return tuple((mask>>i)&1 for i in range(4))+(0,)

@lru_cache(None)
def inv(mask):
    p=momentum(mask)
    return dot(p,p)

def uv(f,loop):
    n=len(loop)
    P=momentum(loop[-1])
    p2=inv(loop[-1])
    out=zero
    for e,c in f.terms():
        a,*rest=map(int,e)
        l2,*linear=rest[6:]
        ids=[i for i,j in enumerate(linear) for _ in range(j)]
        degree=2*l2+len(ids)
        if degree<2*n-4:continue
        assert degree<=2 and (n==2 or n==3)
        if degree==0:g=one
        if degree==1:g=-dot(E[ids[0]],P)
        if degree==2:
            if l2:
                if n==2:continue
                g=one
            else:
                x,y=(E[i] for i in ids)
                if n==2:g=(4*dot(P,x)*dot(P,y)-p2*dot(x,y))*fmpq(1,3)
                else:g=dot(x,y)
        out+=R.from_dict({(0,*rest[:6],0,0,0,0,0):c*4**a})*g
    return out

def born(side):
    a,b,ds=tree(ORDERS['D'],side)
    a=tuple(G if x==T else x for x in a); b=(G,)
    return Diagram('born','',a,b,ds,(),one,())

def uvcheck(tab):
    """Remove internal external-tree denominators, verify residue before summing colors."""
    counts=Counter()
    for (name,k,side,col,ext,loop),f in tab.items():
        g=uv(f,loop)
        if len(loop)>3:
            assert not g
            counts['finite']+=1
            continue
        lead=1 if ('L' in name or name=='tripleq2') else -1
        words,ds=traces(born(lead),k,side)
        expected=spin(words).subs({'D':4})
        x=list(ext)
        for d in ds:x.remove(d)
        for d in x:expected*=inv(d)
        fac=1
        if name.startswith('primary') and name.endswith('11'):fac=-1
        elif name.startswith('triple'):fac=3
        elif name.startswith('quark'):fac=fmpq(-4,3)
        elif name.startswith('glue'):fac=fmpq(19,12)
        elif name.startswith('ghost'):fac=fmpq(1,12)
        if g!=expected*fac:
            print(name,k,side,'found / expected',g(*([2]*12))/expected(*([2]*12)))
            raise AssertionError(str((g-expected*fac).factor())[:300])
        counts[str(fac)]+=1
    return dict(counts)

def wardcheck():
    # Conserved current on conjugate tree and transversality of direct tree.
    results=Counter()
    for k in ORDERS:
        for side in (1,-1):
            for pol in ('photon','gluon'):
                a=born(side)
                total=zero
                for sign in (1,-1):
                    words,ds=traces(a,k,sign)
                    # The photon has one label H per side. T appears on the two tree lines.
                    def replacement(x):
                        if pol=='photon' and x==H:return PH
                        if pol=='gluon' and x==T:return add(*(E[i] for i in ORDERS[k][2:]))
                        return x
                    w=tuple(tuple(map(replacement,v)) for v in words)
                    total+=spin(w)*inv(tree(ORDERS[k],-sign)[2][0])
                assert not total
                results[pol]+=1
    return dict(results)

def gamma(d):
    ident=np.eye(2)
    x=np.array([[0,1],[1,0]],complex)
    y=np.array([[0,-1j],[1j,0]])
    z=np.diag([1,-1])
    basis=[]
    for i in range(d//2):
        for v in [x,y]:
            a=np.array([[1]])
            for j in range(d//2):
                a=np.kron(a,z if j<i else v if j==i else ident)
            basis.append(a if not basis else 1j*a)
    return np.array(basis)

def explicit(d):
    """All external components integral. Use extra-dimensional loop components when d>4."""
    mom=np.zeros((5,d),int)
    mom[:,:4]=[[1,1,0,0],[1,0,-1,0],[1,0,0,1],[3,-2,1,-2],[2,1,-2,3]]
    if d>4:
        mom[3,1]=0
        mom[3,4]=2
        mom[4,4:]=np.arange(1,d-3)
    metric=np.full(d,-1)
    metric[0]=1
    dots=(mom*metric)@mom.T
    assert not np.diag(dots)[:4].any()
    point=(d,*[int(2*dots[i,j]) for i,j in edges],int(dots[4,4]),*[int(2*t) for t in dots[4,:4]])
    gam=gamma(d)
    @lru_cache(None)
    def slash(p):
        return np.einsum('i,ijk->jk',(np.array(p)@mom)*metric,gam)
    @lru_cache(None)
    def lset(num):
        inds=np.indices((d,)*num).reshape(num,-1)
        return inds,metric[inds].prod(axis=0)
    def measure(words):
        mus=sorted(set(x for w in words for x in w if isinstance(x,int)))
        indices,sign=lset(len(mus))
        mats={x:gam[indices[i]] for i,x in enumerate(mus)}
        ans=-sign
        for w in words:
            tr=np.eye(gam.shape[-1])
            for x in w:tr=tr@(mats[x] if x in mats else slash(x))
            ans=ans*(4/gam.shape[-1])*np.trace(tr,axis1=-2,axis2=-1)
        return ans.sum()
    maxdiff=0; num=0
    for g in diagrams():
        for k,side in product(ORDERS,(1,-1)):
            if not weights(g.col,k):continue
            words,ext=traces(g,k,side)
            a=measure(words)
            b=float(spin(words)(*point))
            maxdiff=max(maxdiff,float(abs(a-b)))
            num+=1
    assert maxdiff==0
    return dict(n=num,error=maxdiff,point=point)

def colorcheck():
    err={}
    for n in range(2,6):
        t=[]
        for i,j in combinations(range(n),2):
            m=np.zeros((n,n),complex)
            m[i,j]=.5
            t.extend([m+m.T,1j*(m.T-m)])
        for i in range(1,n):
            t.append(np.diag([1]*i+[-i]+[0]*(n-1-i))/np.sqrt(2*i*(i+1)))
        t=np.asarray(t)
        O=np.einsum('aij,akl->ijkl',t,t)
        TT=t[:,None]@t[None,:]
        v=np.einsum('aij,bjk,akl->bil',t,t,t)
        f=-2j*np.einsum('abij,cji->abc',TT-TT.swapaxes(0,1),t)
        ff=np.einsum('acd,bcd->ab',f,f)
        F=(n*n-1)/(2*n)
        nf=5
        factors=dict(F=F,A=n,f=nf/2)
        mats={'F':np.einsum('aij,ajk,bkl,bmn->ilmn',t,t,t,t,optimize=True),
              'A':np.einsum('ab,aij,bkl->ijkl',ff,t,t),
              'A/2':-1j*np.einsum('abc,abij,ckl->ijkl',f,TT,t,optimize=True),
              'F-A/2':np.einsum('bij,bkl->ijkl',v,t),
              'f':np.einsum('amn,bnm,aij,bkl->ijkl',t,t,t,t,optimize=True)*nf,
              'parallel':np.einsum('abij,abkl->ijkl',TT,TT),
              'reverse':np.einsum('abij,bakl->ijkl',TT,TT)}
        diff=[]
        for col,m in mats.items():
            for k in ['D','X','Y']:
                g=O.transpose(np.argsort(ORDERS[k]))
                a=np.vdot(g,m)*(nf if k=='D' else -1)/n
                b=sum(float(c)*np.prod([factors[i] for i in key]) for key,c in weights(col,k).items())
                diff.append(float(abs(a-b)))
        z=np.vdot(O,(mats['parallel']+mats['reverse'])/2)/n
        diff.append(float(abs(z-(n*n-1)*(n*n-4)/n**2/16)))
        assert max(diff)<1.e-11
        err[n]=max(diff)
    return err

def check_file(tab):
    table=defaultdict(lambda:zero)
    for (name,k,side,col,ext,loop),f in tab.items():
        for color,c in weights(col,k).items():table[(color,ext,loop)]+=f*c
    obj=json.loads(gzip.decompress(TARGET.read_bytes()))
    nterms=0
    for color,ext,loop,entries in obj['rows']:
        f=R.from_dict({tuple(e):fmpq(p,q) for p,q,*e in entries})
        assert len(f)==len(entries)
        assert 16*f==table.pop((color,tuple(ext),tuple(loop)))
        nterms+=len(entries)
    assert not any(table.values())
    return dict(rows=len(obj['rows']),terms=nterms)

def main():
    tab,rt=reduced()
    result=dict(diagrams=len(rt),pairs=len(tab),UV=uvcheck(tab),Ward=wardcheck(),
                matrix_color=colorcheck(),matrix_spin={d:explicit(d) for d in (4,6)},serialized=check_file(tab))
    print(result)
    (ROOT/'results/v4q_check.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
