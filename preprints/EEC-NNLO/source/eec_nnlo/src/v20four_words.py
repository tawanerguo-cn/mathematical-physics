"""Exact t primitives, including rational endpoint terms. Each entry is
a polynomial in log and Li2 times a GPL at argument one, with coefficients
rational in the remaining energy k and the angle z."""
from v20four_gpl import *
from v20four_reduction import lift
from collections import defaultdict
letters={}
def ref(a):
    key=description(a)
    assert key in alphabet,key
    j=alphabet.index(key);letters[j]=a
    return j
def lead(p):
    j=min(int(w[0])for w,q in p.terms())
    return ring.from_dict({(0,)+tuple(w[1:]):q for w,q in p.terms()if w[0]==j}),j
def at0(p,log=False):
    n,i=lead(p.num);d,j=lead(p.den)
    if log:return Rat(n,d).reduce()
    assert i>=j
    return Rat(n,d).reduce() if i==j else Rat(0)
def dlog(f):
    a={}
    for u,sign in ((f.num,1),(f.den,-1)):
        for p,n in linear(u):
            if degree(p):
                j=ref(root_t(p))
                a[j]=a.get(j,0)+sign*int(n)
    return {j:v for j,v in a.items()if v}
def inc(dst,k,v):
    if not v:return
    if k not in dst:dst[k]=v
    else:dst[k]+=v
def add(*terms):
    out={}
    for c,m in terms:
        for i,w in m.items():inc(out,i,w*c)
    return {i:w for i,w in out.items()if w}
def logexpr(f):
    a=dlog(f)
    r=description(at0(f,True))
    out={((r,),(),()):Q(1)}if r!='1' else {}
    for j,w in a.items():out[(),(),(j,)]=Q(w)
    return out
def times(l,r,half=False):
    out={}
    for (L,D,W),a in l.items():
        for (H,K,V),c in r.items():
            assert len(W)<=1 and len(V)<=1
            q=a*c/(2 if half else 1)
            inc(out,(tuple(sorted(L+H)),D+K,W+V),q)
            if W and V:inc(out,(tuple(sorted(L+H)),D+K,V+W),q)
    return out
def dilogexpr(f):
    p=description(at0(f))
    out={((),(p,),()):Q(1)}if p!='0' else {}
    for j,v in dlog(f).items():
        for (L,D,W),u in logexpr((1-f).reduce()).items():inc(out,(L,D,(j,)+W),-u*v)
    return out

const={((),(),()):Q(1)}
def expansion(j):
    _,d,li=masters(j>=8)[j%8]
    L=logexpr(d)
    if j%8==7:
        H=logexpr(1/q)
        return [{},H,add((2,H),(1,times(L,H)),(-1,dilogexpr(li[0])),(1,dilogexpr(li[1])))]
    F=times(L,L,True)
    if j%8==0:return [const,L,F]
    a=Q(1,2)if j%8>2 else Q(1)
    return [add((a,const)),add((2*a,const),(a,L)),
            add((2*a,L),(a,F),*((1,dilogexpr(r))for r in li))]

@lru_cache(None)
def integral(p,n,W):
    # p=None -> t^n, else (t-a_p)^(-n).
    if p is not None and n==1:return {(p,)+W:Rat(1)}
    if p is None:
        C=Rat(1)/ (n+1)
        out={W:C}
    else:
        r=letters[p]
        assert r.num and r.num!=r.den
        C=Rat(1)/(1-n)
        out={W:C*(1-r)**(1-n)}
        if not W:inc(out,(),-C*(-r)**(1-n))
    def take(a,m,w):
        for key,v in integral(a,m,W[1:]).items():inc(out,key,-C*w*v)
    if W:
        h=W[0];a=letters[h]
        if p is None:
            for i in range(n+1):take(None,i,a**(n-i))
            take(h,1,a**(n+1))
        elif h==p:take(p,n,Rat(1))
        else:
            D=(a-r).reduce()
            take(h,1,D**(1-n))
            for j in range(1,n):take(p,j,-D**(j-n))
    return {w:v.reduce()for w,v in out.items()if v}

def word_table(data):
    global alphabet
    alphabet=data['alphabet_t']
    expansions=[expansion(j)for j in range(16)]
    assert len(letters)==len(alphabet)
    result=[]
    needed={(j,a,n)for col in data['partial']for j,v in col for a,n,p,r in v}
    arg=set()
    for j,a,n in sorted(needed,key=lambda x:(x[0],str(x[1]),x[2])):
        p=alphabet.index(a) if a is not None else None
        vals=[]
        for E in expansions[j]:
            row={}
            for (L,D,W),q in E.items():
                for word,V in integral(p,n,W).items():
                    inc(row,(L,D,word),V*q)
            v=[]
            for (L,D,W),u in row.items():
                if not u:continue
                u=u.reduce()
                v.append([L,D,W,*write_term(u)])
                for w in (u.den,):
                    for f,n0 in w.factor()[1]:
                        assert not degree(f)
                        arg.add(variable(f))
            vals.append(v)
        result.append([j,a,n,vals])
    assert arg<=set(data['alphabet_k_polys']),arg-set(data['alphabet_k_polys'])
    return dict(alphabet_t=alphabet,vars=data['vars'],blocks=result)
if __name__=='__main__':
    data=json.loads(gzip.decompress((root/'results/v20four_gpl.json.gz').read_bytes()))
    out=word_table(data)
    print(len(out['blocks']),sum(len(r)for _,_,_,v in out['blocks']for r in v))
    with gzip.GzipFile(str(root/'results/v20four_words.json.gz'),'wb',mtime=0)as f:
        f.write(json.dumps(out,separators=(',',':')).encode())
