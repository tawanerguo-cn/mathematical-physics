"""Flat logarithmic connection for the leading and marked angular
periods after eliminating t. All residues are computed over Q(k,z)."""
import v20fourw_de as de
from v20fourw_de import *
from v20four_reduction import ring
from flint import fmpq_mat as Mat

@lru_cache(None)
def setup():
    f=json.loads((root/'results/v20fourw_de.json').read_text(encoding='utf-8'))
    return f
def as_list(d):
    return [[i,j,s,str(w)]for (i,j,s),w in d.items()if w]
def parts(p):
    h=Counter()
    for P,s in ((p.num,1),(p.den,-1)):
        for f,n in P.factor()[1]:
            if f.degrees()[1]:h[variable(f)]+=s*int(n)
    return {k:v for k,v in h.items()if v}
def residues_k(r):
    if not r:return {}
    out={};check=Rat(0)
    for f,n in r.den.factor()[1]:
        if not f.degrees()[1]:continue
        assert int(n)==1
        a=r.num%f
        d=f.derivative(1)
        m=((r.den//f)*d)%f
        assert m and a
        c=a.leading_coefficient()/m.leading_coefficient()
        assert not a-c*m
        check+=c*Rat(d,f)
        out[variable(f)]=c
    assert not (check-r).reduce()
    return out

@lru_cache(None)
def angular(r):
    data=setup()
    T=data[str(r)]
    names=list(T)
    M=Counter();U=Counter()
    de.axis=1
    try:
        dk=table(r)
        for i,name in enumerate(names):
            for dst in sorted(set(T[name])|set(dk[name])):
                R=dk[name].get(dst,Rat(0))
                j=names.index(dst)
                for a,w in T[name].get(dst,{}).items():
                    M[i,j,a]+=Q(w)
                    h=parse(a)
                    R+=der(h)*Q(w)/(t-h)
                R=R.reduce()
                assert not R or not (degree(R.num)or degree(R.den))
                for p,w in residues_k(R).items():U[i,j,p]+=w
    finally:de.axis=0
    return M,U,names
def phase(j):
    f=(v*{0:g,1:A,5:m}[j]).reduce()
    T=de.dlog(logd(f))
    from v20four_words import lead
    def high(P):
        n=degree(P)
        return ring.from_dict({(0,)+tuple(h[1:]):w for h,w in P.terms()if h[0]==n})
    base=parts(Rat(high(f.num),high(f.den)).reduce())
    return T,base
@lru_cache(None)
def build(j):
    M0,U0,names=angular(2 if j==1 else 1)
    M=M0.copy();U=U0.copy();letters=setup()['letters']
    t_phase,k_phase=phase(j)
    for i in range(len(names)):
        for s,v0 in t_phase.items():M[i,i,s]+=Q(v0)
        for s,v0 in k_phase.items():U[i,i,s]+=v0
    assert set(s for _,_,s in M)<=set(letters)
    L=Counter();n=len(names)
    for p,w in enumerate(letters):
        for (i,l,u),c in U.items():L[p*n+i,p*n+l,u]+=c
        for a,h in enumerate(letters):
            if h==w:continue
            diff=parts((parse(w)-parse(h)).reduce())
            for (i,l,s),v0 in M.items():
                if s!=h or not v0:continue
                for q,c in diff.items():
                    L[p*n+i,p*n+l,q]+=c*v0
                    L[p*n+i,a*n+l,q]-=c*v0
    W=as_list(L)
    vals={}
    for s in ('0','1','inf'):
        R=Mat(n,n)
        for (i,k,u),w in M.items():
            if s=='inf' or u==s:R[i,k]+=w
        fact=R.charpoly().factor()
        vals[s]=[(str(p),int(e))for p,e in fact[1]]
    print(j,'links',len(W),len(set(x[2]for x in W)),vals,flush=True)
    return dict(mark=j,letters=letters,names=names,angular=as_list(M),base=as_list(U),matrix=W,spectrum=vals)
def archive():
    path=root/'results/v20fourw_gauss.json.gz'
    data={str(j):build(j)for j in (0,1,5)}
    with gzip.GzipFile(str(path),'wb',mtime=0)as f:
        f.write(json.dumps(data,separators=(',',':')).encode())
@lru_cache(None)
def get(j):
    return json.loads(gzip.decompress((root/'results/v20fourw_gauss.json.gz').read_bytes()))[str(j)]
if __name__=='__main__':archive()
