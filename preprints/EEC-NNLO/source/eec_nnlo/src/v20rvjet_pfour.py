"""Top power of a raw pentagon without fractional powers expanded away."""
from v20rvjet_pcout import *
wz,eps=sy.symbols('wz eps')
def power_pair(H,M,Z,slope,fs,lo,V,row,sel,coeff):
    pole=list(np.flatnonzero(H[sel[0]]<=0))
    free=list(np.flatnonzero(H[sel[0]]>0))
    assert len(pole)==4 and len(free)==2 and all(slope[pole]),('bad pole',H[sel[0]],V[sel[0]])
    assert any(M[3,pole])
    assert all(V[z,9]==1 for z in sel)
    coeff=sy.Rational(coeff,prod(map(int,slope[pole])))
    low=np.min(H[sel,:],axis=0)
    L=[int(q)for q in np.flatnonzero(low<0)]
    if L:assert len(L)==1 and low[L[0]]==-1,('high pole',low)
    nu=L[0]if L else None
    regular=[p for p in pole if p!=nu]
    include=bool(L and M[3,nu]==1 and not any(M[3,regular]))
    W0=wz if include else sy.S.One
    numer=defaultdict(Q)
    for z in sel:
        a=int(H[z,nu]+1)if L else 0
        numer[(*H[z,free],int(V[z,8]+lo[8]),a)]+=row[z][1]
    val=sum(mon(t[:2])*W0**t[2]*eps**t[3]*sy.Rational(str(v0))for t,v0 in numer.items())
    if not val:return 0
    for i in range(9,len(fs)):
        if not lo[i]:continue
        a0=0
        for m0,h in fs[i].terms():
            t=np.array(m0[:8],dtype='int32')@M-Z[i]
            if any(t[regular]):continue
            a=int(t[nu])if L else 0
            if a<=1:a0+=sy.Rational(str(h))*mon(t[free])*W0**int(m0[8])*eps**a
        val*=a0**lo[i]
    if L:
        main=val.diff(eps).subs(eps,0)
        if include:
            z=val.subs(eps,0)
            extra=(z.diff(wz)+z.diff(wz,2)).subs(wz,1)
            main=main.subs(wz,1)+extra*mon(M[3,free])
        val=main
    return sy.factor(val*coeff/u/v)
def chart(soft,meas,color,subset):
    fs=factors(soft);lo,U=full(color,subset,soft,meas)
    weights=(2,2,2,1-3*(soft==meas),0,0,0,0,0,0,1,0,0,0,0,-8,-2)
    row=[(m,w)for m,w in U.terms()if m[9]<=2]
    V=np.array([m for m,w in row],dtype='int32')
    mats=[np.array(sup(f),dtype='int32')for f in fs]
    for i,j in product(range(3),range(4,8)):
        axes=mask(i,j)
        for t in faces(fs,lo,axes):
            M=np.array(t,dtype='int32').T
            Z=np.stack([np.min(A@M,axis=0)for A in mats],axis=0)
            H=V[:,:8]@M+np.array(lo)@Z
            C=np.sum(H<=0,axis=1)+1-V[:,9]
            sel=np.flatnonzero(C>=4)
            if not len(sel):continue
            slope=np.array(weights)@Z
            groups=defaultdict(list)
            for z in sel:
                groups[tuple(map(int,np.flatnonzero(H[z]<=0)))].append(z)
            det=abs(int(fmpz_mat(M[axes,:].tolist()).det()))
            for p,sel0 in groups.items():
                value=power_pair(H,M,Z,slope,fs,lo,V,row,sel0,8*det)
                if not value:continue
                free=[k for k in range(6)if k not in p]
                yield i,j,tuple(t[k]for k in p),tuple(t[k]for k in free),value
def solve(c):
    hard=selected(c)
    groups={'hard':hard,'easy':tuple(y for y in lattice(c)if y not in hard)}
    data={}
    for tag,subset in groups.items():
        slabs={}
        for i,j in product(range(3),repeat=2):
            arr=list(chart(i,j,c,subset))
            if arr:
                v0=sy.expand(sum(integrate(t[-1])for t in arr))
                slabs[str((i,j))]=dict(nonzero=len(arr),K=v0,faces=arr)
                print(c,tag,i,j,len(arr),v0,flush=True)
        v0=sy.expand(sum(a['K']for a in slabs.values()))
        print(c,tag,'sum',v0,flush=True)
        data[tag]=dict(subset=subset,slabs=slabs,K=v0)
        (results/f'v20rvjet_pfour_{c}.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    for c in sys.argv[1:]or ['FFF','FFA','FAA']:solve(c)

