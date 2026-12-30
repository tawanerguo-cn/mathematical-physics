"""Parse exact rational coefficients of EERAD3 tjme20, tjme11, tjmeRR."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import re
import tarfile,io,urllib.request
ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'refs'/'reference'/'eerad'/'src'/'Zqq'/'vvirtZQ.f'
DIGEST='ab01946f957a6513b7a0ac84b8ee5ebab6dff39fae7bbd6b7f1fb53a2d07c0c3'

def read_member(suffix):
    filename=ROOT/'refs'/'reference'/'eerad'/suffix
    if filename.is_file():return filename.read_bytes()
    bundle=ROOT/'refs'/'reference'/'eerad.tar.gz'
    commit='36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9'
    url=f'https://gitlab.com/eerad-team/releases/-/archive/{commit}/releases-{commit}.tar.gz'
    raw=bundle.read_bytes() if bundle.is_file() else urllib.request.urlopen(url,timeout=60).read()
    if sha256(raw).hexdigest()!='1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb':
        raise ValueError('Unexpected EERAD3 archive')
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        member,=[n for n in tf.getnames() if n.endswith('/'+suffix)]
        return tf.extractfile(member).read()

def statements():
    buf=None
    data=read_member('src/Zqq/vvirtZQ.f')
    if sha256(data).hexdigest()!=DIGEST:raise ValueError('unexpected EERAD3 source')
    for line in data.decode().splitlines():
        if not line.strip() or line[0]!=' ':continue
        if line[5:6]==' ':
            if buf is not None:yield buf
            buf=line[6:].strip()
        else:
            assert buf is not None
            buf+=line[6:].strip()
    if buf:yield buf

def terms(s):
    assert not re.search(r'\.\d',s)
    s=s.replace(' ','').replace('.','').replace('**','^')
    mult=Fraction(1)
    e=[0]*6
    p2=z3=0
    is_T=False
    if '*(' in s and s[0]=='+' and re.search(r'\*\([+-]',s):
        m=re.match(r'^\+(.*?)\*\(([+-].*)\)$',s)
        if not m:raise ValueError(s)
        head,s=m.groups()
        labels=['y','z','(1-y-z)','(1-y)','(1-z)','(y+z)']
        for q in head.split('*'):
            if q=='zeta2':mult/=6;p2=1
            elif q=='zeta3':z3=1
            elif q=='zeta4':mult/=90;p2=2
            elif q=='t':is_T=True
            else:
                k,_,exp=q.partition('^')
                e[labels.index(k)]+=int(exp.strip('()') or '1')
    if is_T:
        assert not any(e)
        mono=[((1,-1,0,0,0,0),1),((-1,1,0,0,0,0),1),((-1,-1,1,0,0,0),2)]
    else:mono=[(tuple(e),1)]
    assert s[0] in '+-'
    for sign,token in re.findall(r'([+-])([^+-]+)',s):
        h,g=(),()
        c=mult*(1 if sign=='+' else -1)
        for q in token.split('*'):
            m=re.fullmatch(r'(GYZ|HZ)([1234])\(([0-3,]+)\)',q)
            if m:
                w=tuple(map(int,m[3].split(',')))
                assert int(m[2])==len(w)
                if m[1]=='GYZ':
                    assert not g
                    g=w
                else:
                    assert not h and max(w)<=1
                    h=w
                    c*=(-1)**h.count(1)
            else:c*=Fraction(q)
        for a,b in mono:yield a,(h,g),c*b,p2,z3

@lru_cache(None)
def tables():
    out=defaultdict(list)
    for line in statements():
        m=re.fullmatch(r'([A-G](?:R|20|11))=\1([+-].*)',line.replace(' ',''))
        if m:out[m[1]].extend(terms(m[2]))
        elif re.match(r'([A-G](?:R|20|11))\s*=',line):
            assert re.fullmatch(r'([A-G](?:R|20|11))\s*=\s*0\.',line),line
    assert len(out)==19
    # The only origin pole after the t² factor is spurious. Combine
    # w/y³ - 2w²/y³ + w³/y³ first, at each word and transcendental power.
    e3=defaultdict(lambda:defaultdict(Fraction))
    c11=[]
    for e,hg,c,p2,z3 in out['C11']:
        if e[0]==-3:
            assert not any(e[2:])
            e3[hg,p2,z3][e[1]]+=c
        else:c11.append((e,hg,c,p2,z3))
    assert len(e3)==12
    for (hg,p2,z3),v in e3.items():
        assert set(v)=={1,2,3} and v[2]==-2*v[1] and v[3]==v[1]
        c11.append(((-3,1,0,0,2,0),hg,v[1],p2,z3))
    out['C11']=c11
    return dict(out)

@lru_cache(None)
def select(channel):
    table=tables()
    keys=[channel] if channel in table else [channel+suffix for suffix in ('20','11','R')]
    result=defaultdict(Fraction)
    for key in keys:
        for e,hg,c,p2,z3 in table[key]:
            # The common projector in amplitude_qqg.py carries -1/8.
            result[e,hg,p2,z3]-=c
    return [(e,hg,c,p2,z3) for (e,hg,p2,z3),c in result.items() if c]

def color_components(z,nmax=82,f=None):
    """Return stripped three-body NS VV incl. EERAD3 integrated subtraction."""
    from amplitude_qqg import stripped,LD
    A,B,C,D,E,F=[stripped(z,nmax=nmax,f=f or LD,channel=k) for k in 'ABCDEF']
    return {'CF^3':8*C,'CF^2 CA':-4*B-8*C,'CF CA^2':2*(A+B+C),
            'CF^2 TF nf':-8*E,'CF CA TF nf':4*(D+E),'CF (TF nf)^2':8*F}

def Cqqg_NS_antenna(z,nc=3,nf=5,nmax=82,f=None):
    """Finite non-singlet VV in EERAD3, not the physical sum over cuts."""
    from amplitude_qqg import LD
    M=color_components(z,nmax=nmax,f=f or LD)
    CA=(f or LD)(nc)
    CF=(CA-1/CA)/2
    Tn=(f or LD)(nf)/2
    return sum(u*v for u,v in zip(M.values(),[CF**3,CF**2*CA,CF*CA**2,CF**2*Tn,CF*CA*Tn,CF*Tn**2]))

if __name__=='__main__':
    print({k:len(v) for k,v in tables().items()})
