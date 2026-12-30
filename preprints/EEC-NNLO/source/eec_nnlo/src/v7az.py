"""A second untruncated RR integration, over a transverse relative azimuth.
See derivations/v7energy.md. The conditional variables depend on the pole group.
"""
from v7energy import *
from v4moments import rrblocks
from flint import fmpq_mpoly_ctx
R=fmpq_mpoly_ctx.get(('v','x'))
V,X=R.gens()
I=R.constant(1)
def to2(u):
    return R.from_dict({(i,0):a for i,a in enumerate(u.coeffs()) if a})
def to1(u,k=0):
    if not u:return P()
    assert u.degrees()[1-k]==0
    a=[0]*(u.degrees()[k]+1)
    for e,c in u.terms():a[int(e[k])]=c
    return P(a)
def rev(A):
    n=A.degrees()[0]
    return R.from_dict({(n-i,j):c for (i,j),c in A.terms()})
def coefficient(A,k):
    return to1(R.from_dict({(0,j):a for (i,j),a in A.terms() if i==k}),1)
def orbit(shape,g):
    z,S,r,q,h=shape
    T=z*S/(1-z+z*S)
    d=[u*w/T for u,w in zip(r,q)]
    L=1/T-1
    k,l=list(combinations(range(3),2))[g]
    u=3-k-l
    t=(r[k]+r[l])*(q[k]+q[l])/T-h[g]
    a=t+d[k]-d[l];b=L-t-d[u]
    d1=4*t*d[k]-a*a;d2=4*t*d[u]-b*b
    assert t>0 and d1>0 and d2>0
    mid=(r[k]*q[u]+r[u]*q[k])/T-a*b/(2*t)
    width2=d1*d2/(4*t*t)
    idx=list(combinations(range(3),2)).index(tuple(sorted((k,u))))
    return idx,mid,width2,t,d1,d2
def make(shape,pair,g):
    z,S,r,q,h=shape
    A=Fibre(pair,*shape)
    free,mid,width2,*_=orbit(shape,g)
    rest=[i for i in range(5) if i not in pair]
    s={p:to2(x) for p,x in A.s.items()};H=to2(A.H)
    for j,p in enumerate(combinations(rest,2)):
        if j!=g:s[p]=S*H*(X if j==free else 1-h[g]-X)
    assert sum(s.values())==H
    return A,s,mid,width2
def masses(s):
    return {m:sum((x for (i,j),x in s.items() if m>>i&1 and m>>j&1),R.constant(0)) for m in range(32) if m.bit_count()>=2}
def together(A,s,blocks,e):
    mm=masses(s)
    tab=defaultdict(lambda:defaultdict(lambda:R.constant(0)));maxpow=defaultdict(Counter)
    polys=[s[i] for i in A.edges]
    for c,w,ext,p in blocks:
        c0=w(e)
        if not c0:continue
        ext=tuple(sorted(ext))
        tab[c][ext]+=p.compose(*polys)*c0
        maxpow[c]|=Counter(ext)
    for c,d in tab.items():
        den=prod(mm[i]**j for i,j in maxpow[c].items())*to2(A.H)
        num=sum(b*prod((mm[i]**j for i,j in (maxpow[c]-Counter(ext)).items()),start=I) for ext,b in d.items())*to2(U**2)
        gc=num.gcd(den)
        if num:yield c,num//gc,den//gc
def isolate(num,den,f,j):
    # local inverse modulo f^j. f v-only, of degree 1 or 2
    powf=f**j
    D=den//powf;d=D%f
    assert f.degrees()[1]==0
    if f.degrees()[0]==1:star=I
    else:
        u=to1(f);assert u.degree()==2
        star=d.compose(-V-u[1]/u[2],X)
    norm=(d*star)%f
    assert norm.degrees()[0]==0 and norm
    err=(norm-(D%powf)*star)%powf
    assert not err%f
    inv=sum((err**a*norm**(j-1-a) for a in range(j)),start=R.constant(0))*star
    out=((num%powf)*inv)%powf
    assert not (out*D-num*norm**j)%powf
    return out,to1(norm,1)**j
def separate(num,den,g,common):
    # coefficient for each v shape represented as a rational function of x
    result={}
    for f,n in den.factor()[1]:
        if f.degrees()[1] or not f.degrees()[0]:continue
        fk=key(to1(f))
        if g and fk in common:continue
        if g==0:common.add(fk)
        a,b=isolate(num,den,f,n)
        for j in range(n,0,-1):
            a,u=divmod(a,f)
            for k in range(f.degrees()[0]):
                p=coefficient(u,k)
                if p:
                    h=p.gcd(b)
                    result[fk,j,k]=p//h,b//h
    if not g and num.degrees()[0]>=den.degrees()[0]:
        n=num.degrees()[0]-den.degrees()[0]+1
        a,b=isolate(rev(num),rev(den)*V**n,V,n)
        for k in range(n):
            p=coefficient(a,k)
            if p:
                h=p.gcd(b)
                result[(),0,int(n-k-1)]=p//h,b//h
    return result
def projection(y,x):
    out=defaultdict(P)
    for (f,j,k),(a,b) in y.items():out[f,j,0]+=v**k*(a(x)/b(x))
    return out
def audit(src='RRq',pair=(0,2),e=Q(-1,3),shape=None):
    if shape is None:shape=sample(5,extra=True)
    start=time.time()
    blocks=list(rrblocks(src))
    common=defaultdict(set);full=defaultdict(lambda:defaultdict(P))
    out=[]
    for g in range(3):
        A,s,mid,w=make(shape,pair,g)
        x=shape[-1][orbit(shape,g)[0]]
        for c,num,den in together(A,s,blocks,e):
            y=separate(num,den,g,common[c])
            if not y:continue
            for i,b in projection(y,x).items():full[c][i]+=b
            nn=0;deg=0
            for a,b in y.values():
                for f,j in b.factor()[1]:
                    deg=max(deg,f.degree())
                    for r in roots(key(f)):nn+=int(abs(r-real(mid))<=mp.sqrt(real(w)))
            print(src,c,g,len(y),nn,deg,'elapsed',round(time.time()-start,2),flush=True)
            out.append((g,c,y,mid,w))
    original=A.tree(blocks,False)
    for c,y in original.items():
        assert aggregate(y,e)==aggregate(full[c],Q(0)),(src,c)
    return out,A
if __name__=='__main__':
    mp.dps=45
    for s in sys.argv[1:]:audit(s)
