"""Compressed GPL connection for the last detector-energy variable.
Archive a finite nilpotent linear connection, an elementary base point,
and rational boundary/evolution coefficients, rather than expanding the
same GPL words thousands of times."""
from v20four_gpl import *
from v20four_reduction import lift
from flint import fmpq_mpoly
from math import factorial
def jsonload(name):
    return json.loads(gzip.decompress((root/f'results/v20four_{name}.json.gz').read_bytes()))
def unpack(p,d):
    def read(L):
        return ring.from_dict({tuple(w)+(0,)*7:Q(c)for w,c in L})
    return Rat(read(p),read(d))
@lru_cache(None)
def parse(s):
    a=s.replace('k','y').replace('z','g')
    if a.startswith('('):
        p,q=a[1:-1].split(')/(')
        return Rat(fmpq_mpoly(p,ring),fmpq_mpoly(q,ring))
    return Rat(fmpq_mpoly(a,ring))
@lru_cache(None)
def dlog(p):
    if not p or p in ('0','1'):return {}
    r=parse(p)
    if not r:return {}
    out=Counter()
    for P,sign in ((r.num,1),(r.den,-1)):
        for f,n in P.factor()[1]:
            if f.degrees()[1]:out[variable(f)]+=sign*int(n)
    return {i:c for i,c in out.items()if c}
def accum(dst,key,u):
    if not u:return
    if key in dst:dst[key]+=u
    else:dst[key]=u

def combine(data,words):
    refs={}
    for j,a,n,v in words['blocks']:
        row={}
        for h,groups in enumerate(v):
            for l,d,w,p,q0 in groups:
                accum(row,(tuple(l),tuple(d),tuple(w)),unpack(p,q0)*b**h)
        refs[j,a,n]=row
    out=[]
    for idx,c in enumerate(data['partial']):
        col={}
        for j,vals in c:
            for a,n,p,d in vals:
                factor=unpack(p,d)
                for label,Q0 in refs[j,a,n].items():
                    val=factor*Q0
                    v=ring.from_dict({e:r for e,r in val.num.terms()if e[3]<=2})
                    accum(col,label,Rat(v,val.den)*b)
        # boundary term: C + S/2, with the common prefactor external
        h=1+b
        A=X-q;B=Y-q
        F=((X*Y)**2/(2*(1-z*k))).reduce()
        T=lambda i,j,v:(h*(2*i+h*(j*j+v*v)+2*b*j*v)/(j*v)).reduce()
        T2=T(q,A,B);T01=T(A,q,B)+T(B,q,A)
        c0=[(2*(1+2*b)-2*b+b*h/2)*T01,
             (2*(1+2*b)-2*b+b*h/(2*(1+2*h)))*T2,
             b*(1-1/(1+2*h))*T2,Rat(0)][idx]
        s0=[2*(1+2*b)*T2,(1+2*b)*(T01-T2),Rat(0),Rat(0)][idx]
        for soft,val,L in ((False,c0,z*(1-z)*(X*Y)**2*(1-q)),(True,s0,z*z*(X*Y)**2*(1-q)**2)):
            if not val:continue
            U=description(L)
            tmp=trunc((F*val).reduce(),3)
            for j in ([0,2] if soft else [0]):
                for i in range(4-j):
                    label=((U,)*i,('1',)if j else (),())
                    r=tmp*b**(i+j)/factorial(i)
                    accum(col,label,Rat(ring.from_dict({e:w for e,w in r.num.terms()if e[3]<=3}),r.den))
        L={label:v.reduce()for label,v in col.items()if v}
        print('column',idx,len(L),sum(len(v.num)+len(v.den)for v in L.values()),flush=True)
        out.append(L)
    return out
def connection(cols,alphabet):
    slots={}
    stack=[]
    def idx(t):
        if t not in slots:
            slots[t]=len(stack)
            stack.append(t)
        return slots[t]
    coeff=[]
    denoms=set()
    for col in cols:
        row=[]
        for key,v in col.items():
            for f,n in v.den.factor()[1]:
                if f.degrees()[1]:denoms.add(variable(f))
            row.append([idx(key),*write_term(v)])
        coeff.append(row)
    rows=[]
    for l,d,w in stack:
        r=Counter()
        def add(u,k,v):
            for p,c in dlog(u).items():r[idx(k),p]+=c*v
        for i,L in enumerate(l):add(L,(l[:i]+l[i+1:],d,w),1)
        for i,D in enumerate(d):
            if D=='1':continue
            L=description(1-parse(D))
            label=(tuple(sorted(l+(L,))),d[:i]+d[i+1:],w)
            add(D,label,-1)
        path=('1',)+tuple(alphabet[i]for i in w)+('0',)
        for i,u in enumerate(w):
            target=l,d,w[:i]+w[i+1:]
            for j,v in ((i,1),(i+2,-1)):
                if path[i+1]!=path[j]:
                    add(description(parse(path[i+1])-parse(path[j])),target,v)
        rows.append([[a,u,n]for (a,u),n in r.items()if n])
    degree=lambda t:len(t[0])+2*len(t[1])+len(t[2])
    matrix_set=set()
    for i,v in enumerate(rows):
        for a,u,n in v:
            assert degree(stack[i])==degree(stack[a])+1
            matrix_set.add(u)
    return dict(vars=['t','k','z','b'],basis=['G_F','G_A','D_q','E_0'],states=stack,
        matrix=rows,weights=coeff,alphabet_t=alphabet,
        rational_polys=sorted(denoms),connection_polys=sorted(matrix_set),
        stats=dict(states=len(stack),max_degree=max(map(degree,stack)),links=sum(map(len,rows)),
                   coefficients=sum(map(len,coeff))))
if __name__=='__main__':
    data=jsonload('gpl');words=jsonload('words')
    st=time.monotonic()
    Q0=combine(data,words)
    record=connection(Q0,words['alphabet_t'])
    for p in set(record['connection_polys'])|set(record['rational_polys']):
        assert parse(p).num.degrees()[1]<=2,p
    print(record['stats'],record['rational_polys'],record['connection_polys'],time.monotonic()-st)
    with gzip.GzipFile(str(root/'results/v20four_k.json.gz'),'wb',mtime=0)as f:
        f.write(json.dumps(record,separators=(',',':')).encode())
