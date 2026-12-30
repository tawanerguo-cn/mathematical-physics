"""Rational IBP in t for the all-b connection, through b^4 of b^2 W.
First eliminate all higher poles, then infinity. Only the 3 x 260 simple
poles of the Gauss--Manin system remain, with coefficients in Q(k,z)[b]."""
from v20fourw_gauss import *
from v20fourw_reduce import load,basis
from v20four_gpl import substitute,trunc,write_term
from v20four_k import unpack
from math import prod

def project(j,name):
    names=get(j)['names']
    if j==1:
        if name=='N':return 2/(1+3*b),[(names.index('U1'),1)]
    else:
        if name=='B0':return 1/(1+2*b),[(names.index('U1'),1)]
        k=int(name[1:])
        name=['','I6_1','I10_1','I7_1','P6_7','I7_2','P10_7','I7_0'][k]
    i,h=map(int,name[1:].split('_'))
    if name.startswith('I'):
        s=Rat(1)if j==1 or h==0 else (1/A if h==1 else -1/A)
        return (s/norm(i,h)).reduce(),[(names.index(state(i,h)),1)]
    a={(6,7):3,(10,7):4,(10,11):5,(6,11):6}[i,h]
    return ((1 if h==7 else -1)/(A*norm(i,a))).reduce(),[(names.index(state(i,a)),1),(names.index(state(h,a)),-1)]

def expand(c,table):
    for j in (0,5,1):
        letters=get(j)['letters']
        vals=[]
        for name,weight in table[j][c].items():
            u,vec=project(j,name)
            f=(substitute(weight.num,False)/substitute(weight.den,False)*J*u*(4 if j==1 else 1)).reduce()
            w=trunc(f,4)
            if not w:continue
            for p,n,r in split(w):
                a=-1 if p is None else letters.index(description(p))
                if p is not None and n>1:assert p and p-1
                vals.append([a,n,vec,*write_term(r)])
        yield j,vals

def expr(r,h=0):
    return Rat(ring.from_dict({tuple(e[:3])+(e[3]+h,)+tuple(e[4:]):w for e,w in r.num.terms()if e[3]+h<=4}),r.den)
def matrix(j):
    d=get(j);M=defaultdict(list)
    for i,k,s,w in d['angular']:M[i].append((k,d['letters'].index(s),Q(w)))
    return M
def reduce_t(j,vals):
    M=matrix(j)
    L=list(map(parse,get(j)['letters']))
    all0=defaultdict(dict)
    for a,n,vec,p,d in vals:
        w=unpack(p,d)
        for i,c in vec:accum(all0[a,n],i,w*c)
    def matmul(V,a,scale):
        R={}
        for i,w in V.items():
            for k,p,c in M[i]:
                if a<0 or p==a:accum(R,k,w*(c*scale))
        return {i:expr(w,1).reduce()for i,w in R.items()if w}
    def inv(a,n,V):
        # Row inverse of (n-1-b M_a), resp. (n+1+b M_infty).
        f=Q(-1,n+1)if a<0 else Q(1,n-1)
        T={i:(expr(w,1)*f).reduce()for i,w in V.items()if w}
        row=T.copy()
        for k in range(3):
            T=matmul(T,a,f)
            for i,w in T.items():accum(row,i,w)
        return {k:w.reduce()for k,w in row.items()if w}
    def priority(t):
        a,n=t
        return n+1 if a<0 else n-1
    while True:
        a,n=max(all0,default=(0,1),key=priority)
        if priority((a,n))==0:break
        U=inv(a,n,all0.pop((a,n)))
        T={}
        for i,w in U.items():
            for k,p,c in M[i]:
                if a!=p:accum(T,(k,p),w*c)
        for (i,p),w in T.items():
            if not w:continue
            w=w.reduce()
            if a<0:
                accum(all0[p,1],i,w*L[p]**(n+1))
                for k in range(n):accum(all0[-1,k],i,w*L[p]**(n-k))
            else:
                D=(L[p]-L[a]).reduce()
                accum(all0[p,1],i,w*D**(1-n))
                for k in range(1,n):accum(all0[a,k],i,-w*D**(k-n))
    out=[]
    for (p,n),row in sorted(all0.items()):
        assert n==1 and p>=0
        for i,v0 in sorted(row.items()):
            if v0:out.append([p*26+i,*write_term(v0.reduce())])
    return out

def store(indices=(5,3,0,4,1,2)):
    st=time.time();tab=load()
    for c in indices:
        row={}
        for j,vals in expand(c,tab):
            out=reduce_t(j,vals)
            print('color',c,j,'t terms',len(vals),'periods',len(out),'seconds',round(time.time()-st,1),flush=True)
            row[j]=out
        with gzip.GzipFile(str(root/f'results/v20fourw_t{c}.json.gz'),'wb',mtime=0)as f:
            f.write(json.dumps(row,separators=(',',':')).encode())
def getweights(c):
    return json.loads(gzip.decompress((root/f'results/v20fourw_t{c}.json.gz').read_bytes()))
if __name__=='__main__':store()
