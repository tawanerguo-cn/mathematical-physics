"""Finite two-loop singlet/tree qqbar g interference. Inputs hep-ph/0112081 (4.24)."""
import re
from fractions import Fraction
from pathlib import Path
import hashlib
import io
import tarfile
import urllib.request
from functools import lru_cache
from collections import defaultdict
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
def manuscript():
    ref=ROOT/'refs'/'amplitude0112081'
    if (ref/'3jme.tex').is_file():
        data=(ref/'3jme.tex').read_bytes()
    else:
        ar=Path(str(ref)+'.tar.gz')
        raw=ar.read_bytes() if ar.is_file() else urllib.request.urlopen('https://arxiv.org/src/hep-ph/0112081',timeout=45).read()
        with tarfile.open(fileobj=io.BytesIO(raw)) as tf:data=tf.extractfile('3jme.tex').read()
    if hashlib.sha256(data).hexdigest()!='e51fd1be53ef15ab9fbc164420dbfa98ba5ebeee2fbe8c3a07e13d4073aebb58':
        raise ValueError('Unexpected manuscript')
    return data.decode('latin1')

@lru_cache(None)
def g20():
    # Offline coefficient export of (4.24). The original TeX extractor follows.
    ref=ROOT/'refs'/'amplitude0112081'
    table=ROOT/'data/amplitude_G20.json'
    if table.exists() and not (ref/'3jme.tex').exists() and not ref.with_suffix('.tar.gz').exists():
        import json
        if hashlib.sha256(table.read_bytes()).hexdigest()!='a2955af7f4c3f5279d48f6c2c4a090b43193e8b9ba2f24482277843cb5dabb29':
            raise ValueError('G20 checksum')
        return [(tuple(q),(tuple(a),tuple(b)),Fraction(n,d),k,l) for q,a,b,n,d,k,l in json.loads(table.read_text())]
    text=manuscript().split(r'\lefteqn{G_{20}(y,z) =}')[1].split(r'\end{eqnarray}')[0]
    for flag in [r'\nonumber',r'\\','&']:text=text.replace(flag,'')
    text=''.join(text.split()).replace(r'\pi^2','P').replace(r'\zeta_3','Z')
    groups=re.findall(r'\\frac\{([^}]+)\}\{([^}]+)\}\\big\[(.*?)\\big\]',text)
    assert len(groups)==29
    def parsefactor(q):
        q=q.replace('(1-y-z)','x').replace('(1-y)','a').replace('(1-z)','b').replace('(y+z)','c')
        q=q.replace('1-y','a').replace('1-z','b')
        n=re.match(r'^\d+',q)
        scale=int(n.group()) if n else 1
        if n:q=q[len(n.group()):]
        e=[0]*7
        while q:
            mt=re.match(r'([yzxabcP])(?:\^(\d))?',q)
            if mt is None:raise ValueError(q)
            e['yzxabcP'.index(mt.group(1))]+=int(mt.group(2) or 1)
            q=q[len(mt.group()):]
        return scale,e
    for_header=[]
    for top,bot,body in groups:
        if top=='T':
            # y/z+z/y+2x/(yz)
            factors=[(1,(1,-1,0,0,0,0,0)),(1,(-1,1,0,0,0,0,0)),(2,(-1,-1,1,0,0,0,0))]
        else:factors=[parsefactor(top)]
        den,sub=parsefactor(bot)
        body=body.replace('1-z','A').replace('-z','B')
        terms=[]
        for token in re.findall(r'[+-]?[^+-]+',body):
            sign=-1 if token[0]=='-' else 1
            word=token.lstrip('+-')
            h,g=(),()
            for fun,args,ident in re.findall(r'\\([GH])\(([0-9AB,]+);([yz])\)',word):
                ls=tuple('01AB'.index(a) for a in args.split(','))
                if fun=='H':
                    assert ident=='z' and not h
                    h=ls
                    sign*=(-1)**h.count(1)
                else:
                    assert ident=='y' and not g
                    g=ls
            word=word.split(r'\H')[0].split(r'\G')[0]
            word=re.sub(r'\\frac\{([^}]+)\}\{([^}]+)\}',r'\1/\2',word)
            np2,nz3=word.count('P'),word.count('Z')
            q=word.replace('P','').replace('Z','')
            if q.startswith('/'):q='1'+q
            coeff=Fraction(q or '1')*sign
            terms.append(((h,g),coeff,np2,nz3))
        for u,exp in factors:
            qt=Fraction(u,den)
            powers=tuple(a-b for a,b in zip(exp,sub))
            for hg,c,e,f in terms:
                for_header.append((powers[:6],hg,qt*c,powers[6]+e,f))
    return for_header


def deltas(hg):
    """Each entry gives a lower-weight tuple and a dlog of y,z,x,1-y,1-z,1-x or 1+z."""
    h,g=hg
    if h:
        yield (h[1:],g),[1,4][h[0]],1
    adj={ (0,1):None,(0,2):4,(0,3):1,(0,4):0,(1,2):1,(1,3):6,(1,4):3,(2,3):None,(2,4):2,(3,4):5 }
    for i,q in enumerate(g):
        for s,a in ((1,g[i-1] if i else 4),(-1,g[i+1] if i+1<len(g) else 0)):
            if a==q:continue
            k=adj[tuple(sorted((a,q)))]
            if k is not None:yield (h,g[:i]+g[i+1:]),k,s


@lru_cache(None)
def terms_for(channel):
    if channel=='S':return g20()
    from amplitude_antenna import select
    if channel=='*':return g20()+sum((select(k) for k in 'ABCDEF'),[])
    return select(channel)

@lru_cache(None)
def reduction(channel='S'):
    vals=terms_for(channel)
    states=set(hg for _,hg,*_ in vals)
    for level in range(4,0,-1):
        for hg in list(states):
            if sum(map(len,hg))==level:
                states.update(out for out,k,c in deltas(hg))
    states=sorted(states,key=lambda hg:(sum(map(len,hg)),hg))
    idx={k:i for i,k in enumerate(states)}
    mat=defaultdict(int)
    for i,hg in enumerate(states):
        for q,k,c in deltas(hg):mat[k,i,idx[q]]+=c
    return states,idx,[(k,i,j,c) for (k,i,j),c in mat.items() if c]

# Pass longdouble, or mpmath.mpf for arbitrary precision arrays.
LD=np.longdouble
PI2="9.869604401089358618834490999876151135313699407240790626413349376220044822419205"
ZETA3="1.202056903159594285399738161511449990764986292340498881792271555341838205786313"
def zeros(sh,f):
    if f is LD:return np.zeros(sh,dtype=f)
    return np.full(sh,f(0),dtype=object)

def log(x,f):
    if f is LD: return np.log(x)
    import mpmath as mp
    return mp.log(x)

@lru_cache(None)
def words_hg(kind,channel):
    states,idx,A=reduction(channel)
    words={v[kind] for v in states}
    for word in list(words):
        for i in range(1,len(word)+1):words.add(word[i:])
    words=sorted(words,key=lambda w:(len(w),w))
    di={w:i for i,w in enumerate(words)}
    rows=[(i,w[0],di[w[1:]]) for i,w in enumerate(words) if w]
    sel=np.array([di[v[kind]] for v in states])
    arr=np.array(rows,dtype=int)
    takezero=arr[arr[:,1]==0]
    other=arr[arr[:,1]!=0]
    return words,di,sel,arr,takezero,other


def gpl_numeric(x,b,kind=1,nmax=75,f=LD,channel='S'):
    """Evaluate G(w;x) for all required suffixes of the one- or two-dimensional HPL."""
    words,di,sel,rows,zr,oth=words_hg(kind,channel)
    d=len(words)
    letters=np.array([f(0),f(1)] if kind==0 else [f(0),f(1),1-b,-b])
    t=min(x,min(abs(l) for l in letters[1:])/2)
    if t<=0 or x>=letters[1 if kind==0 else 2]:raise ValueError('unphysical endpoint')
    nlog=1+max(len(w) for w in words if set(w)<={0})
    cur=zeros((nlog,d),f)
    cur[0,0]=f(1)
    for k in range(1,nlog):
        cur[k,zr[:,0]]=cur[k-1,zr[:,2]]/k
    geo=zeros((nlog,len(oth)),f)
    ratios=t/letters[oth[:,1]]
    lp=np.array([log(t,f)**k for k in range(nlog)])
    values=cur.T@lp
    for n in range(1,nmax+1):
        geo=(geo+cur[:,oth[:,2]])*ratios
        cur=zeros((nlog,d),f)
        cur[:,oth[:,0]]=-geo
        for k in reversed(range(nlog)):
            if k+1<nlog:cur[k]-=(k+1)*cur[k+1]
            cur[k]/=n
            for j,_,src in zr:
                cur[k,j]+=cur[k,src]/n
        values+=cur.T@lp
    # Ordinary expansions about interior points. Bound ratio to nearest pole by 1/2.
    while t<x:
        delta=min(x-t,t/2,(letters[1 if kind==0 else 2]-t)/2)
        if not delta or t+delta<=t:raise ArithmeticError('step size too small')
        ratios=delta/(letters[rows[:,1]]-t)
        geo=zeros(len(rows),f)
        vec=values.copy()
        for n in range(1,nmax+1):
            geo=(geo+vec[rows[:,2]])*ratios
            vec[0]=f(0)
            vec[rows[:,0]]=-geo/n
            values+=vec
        t+=delta
    return values[sel]


def pointF(y,z,nmax=75,f=LD,channel='S'):
    y,z=f(y),f(z)
    return gpl_numeric(y,z,1,nmax,f,channel)*gpl_numeric(z,0,0,nmax,f,channel)


@lru_cache(None)
def prefactors_cached(f,channel,dps):
    states,idx,mat=reduction(channel)
    powers=sorted(set(e for e,*_ in terms_for(channel)))
    if f is LD:pi2,zeta3=f(PI2),f(ZETA3)
    else:
        import mpmath as mp
        pi2,zeta3=mp.pi**2,mp.zeta(3)
    co=zeros((len(powers),len(states)),f)
    for p,hg,c,a,b in terms_for(channel):
        co[powers.index(p),idx[hg]]+=f(c.numerator)/c.denominator*pi2**a*zeta3**b
    return powers,co


def prefactors(f,channel):
    if f is LD:return prefactors_cached(f,channel,0)
    import mpmath as mp
    return prefactors_cached(f,channel,mp.mp.dps)

def G20(y,z,nmax=75,f=LD,channel='S'):
    y,z=f(y),f(z)
    powers,co=prefactors(f,channel)
    arg=[y,z,1-y-z,1-y,1-z,y+z]
    def factor(e):
        v=f(1)
        for base,k in zip(arg,e):v*=base**k
        return v
    return np.array([factor(e) for e in powers])@co@pointF(y,z,nmax,f,channel)


def poly_times(a,b,nmax):
    return np.convolve(a,b)[:nmax]


def singular_row(p,f):
    n=0
    while p[0]==0:
        p=p[1:]
        n+=1
        if len(p)==0:raise ArithmeticError('identically zero polynomial')
    return n,p


def setup(z,perm,t0,delta,nmax,f,channel):
    # x,y,w = zt(1-t)/b, (1-z)t/b, 1-t. Use polynomials at t0+delta*s.
    powers,co=prefactors(f,channel)
    a,b,c=perm
    t=np.array([t0,delta])
    mt=np.array([1-t0,-delta])
    den=np.array([1-z*t0,-z*delta,f(0)])
    nums=[z*np.convolve(t,mt),np.append((1-z)*t,f(0)),np.convolve(mt,den[:2])]
    # Seven dlog letters plus common denominator, t, 1-t.
    pol=[nums[a],nums[b],nums[c],den-nums[a],den-nums[b],den-nums[c],den+nums[b],den,t,mt]
    factors=[singular_row(r,f) for r in pol]
    v=np.array([j for j,p in factors],dtype=int)
    poly=[np.append(p,zeros(3-len(p),f)) for j,p in factors]
    log1=np.array([p[1]/p[0] for p in poly])
    log2=np.array([p[2]/p[0] for p in poly])
    # coefficients of rational source at center, including dt/ds
    source=zeros((nmax,len(powers)),f)
    # Polynomial positive powers, then series division by the smooth denominators.
    mul={}
    for j,pow6 in enumerate(powers):
        exp=np.array(list(pow6)+[0,-3-sum(pow6),2,2])
        order=v@exp
        if order<0:raise AssertionError('unexpected pole at lower endpoint')
        top=np.array([-delta/8])
        bot=np.array([f(1)])
        for i,q in enumerate(exp):
            if q==0:continue
            if (i,abs(q)) not in mul:
                tmp=np.array([f(1)])
                for _ in range(abs(q)):tmp=np.convolve(tmp,poly[i])
                mul[i,abs(q)]=tmp
            tmp=mul[i,abs(q)]
            if q>0:top=np.convolve(top,tmp)
            else:bot=np.convolve(bot,tmp)
        while len(bot)>1 and not bot[-1]:bot=bot[:-1]
        end=min(nmax-order,len(top))
        source[order:order+end,j]=top[:end]
        for n in range(order,nmax):
            source[n,j]/=bot[0]
            k=min(len(bot),nmax-n)
            source[n+1:n+k,j]-=source[n,j]*bot[1:k]
    return v,log1,log2,source@co


def transport(z,perm,target,nmax=72,f=LD,channel='S'):
    states,idx,mat=reduction(channel)
    N=len(states)
    t=f(0)
    values=zeros(N,f)
    cols=np.array(mat,dtype=int)
    js=cols[:,1]
    ks=cols[:,2]
    coeff=cols[:,3]
    letters=cols[:,0]
    while t<target:
        dt=min(target-t,(1-t)/2)
        if t+dt<=t:raise ArithmeticError('step size too small')
        v,A,B,source=setup(z,perm,t,dt,nmax,f,channel)
        v=v[letters]-v[7]
        # derivative of log(p/q) = derivative of log(p) minus log(q) derivative
        a,b=A[letters],B[letters]
        vs=values.copy()
        pv=zeros(N,f)
        G1=G2=zeros(len(letters),f)
        denominator1=denominator2=zeros(N,f)
        v0=np.where(v!=0)[0]
        if len(v0)>0:
            v0=v0[np.argsort(-js[v0])]
        for n in range(1,nmax+1):
            g=a*(vs[js]-G1)+b*(2*pv[js]-G2)
            q=A[7]*(vs-denominator1)+B[7]*(2*pv-denominator2)
            G1,G2=g,G1
            denominator1,denominator2=q,denominator1
            rhs=source[n-1].copy()
            np.add.at(rhs,ks,-coeff*(g-q[js]))
            rhs/=n
            if len(v0)>0:
                for ii in v0:
                    rhs[ks[ii]]-=rhs[js[ii]]*int(coeff[ii]*v[ii])/n
            pv,vs=vs,rhs
            values+=vs
        t+=dt
    return values


def stripped(z,nmax=72,f=LD,split=None,details=False,channel='S',unsafe_endpoint=False):
    """κ stripped qqg VV singlet. split permits an independent check with another upper endpoint."""
    from itertools import permutations
    if f is LD and not unsafe_endpoint and min(LD(z),1-LD(z))<LD('1e-4'):
        import mpmath as mp
        with mp.workdps(max(mp.mp.dps,len(str(z))+12,42)):
            arg=mp.mpf(str(z))
            if not 0<arg<1:raise ValueError('open interval required')
            guard=int(mp.ceil(-mp.log10(min(arg,1-arg))))
        with mp.workdps(max(mp.mp.dps,len(str(z))+12,32+5*guard)):
            return stripped(str(z),nmax=max(nmax,105+15*guard),f=mp.mpf,split=split,details=details,channel=channel)
    z=f(z)
    if not 0<z<1:raise ValueError('open interval required')
    T=1/(1+(1-z)**f("0.5"))
    if split is not None:T=f(split)
    b=1-z*T
    args=(z*T*(1-T)/b,(1-z)*T/b,1-T)
    out={}
    for a,b,c in permutations(range(3)):
        vals=pointF(args[a],args[b],nmax,f,channel)
        row=transport(z,(a,b,c),T,nmax,f,channel)
        out[a,b,c]=row@vals
    return out if details else sum(out.values())

def Cqqg_singlet(z,nc=3,charges=(2,-1,-1,2,-1),nmax=72,f=LD):
    charge=[f(e) for e in charges]
    N=f(nc)
    kappa=(N-1/N)*(N-4/N)*sum(charge)**2/sum(e**2 for e in charge)
    return kappa*stripped(z,nmax=nmax,f=f)
