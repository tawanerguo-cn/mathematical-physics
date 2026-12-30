"""Alternate singlet calculation from Omega2.out (hep-ph/0206067v2)."""
from amplitude_qqg import ROOT, g20, reduction
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import numpy as np
import re, hashlib, urllib.request, io, tarfile, json

def input_omega():
    ref=ROOT/'refs'/'amplitude0206067'
    if (ref/'Omega2.out').is_file():
        data=(ref/'Omega2.out').read_bytes()
    else:
        ar=ref.with_suffix('.tar.gz')
        raw=ar.read_bytes() if ar.is_file() else urllib.request.urlopen('https://arxiv.org/src/hep-ph/0206067',timeout=45).read()
        with tarfile.open(fileobj=io.BytesIO(raw)) as tf:data=tf.extractfile('Omega2.out').read()
    if hashlib.sha256(data).hexdigest()!='9ef084f763352b75fc267b97d568a7b4462ee28a3c7e5cd7d462fe266a730f62':
        raise ValueError('Unexpected ancillary file')
    return data.decode('ascii')

def interference():
    """Reinsert 8 * [ (1-y)*x/(yw) alpha + (1-y)/y beta - gamma ]."""
    text=input_omega().replace(' ','')
    weights={'alpha2':((-1,-1,1,1,0,0),8),'beta2':((-1,0,0,1,0,0),8),'gamma2':((0,0,0,0,0,0),-8)}
    names=['y','z','[1-y-z]','[1-y]','[1-z]','[y+z]']
    for name,body in re.findall(r'Id(\w+)=(.*?);',text,re.S):
        groups=re.findall(r'\+\(4/N-N\)\*NFV(.*?)\*\(\n(.+?)\n\)',body,re.S)
        assert len(groups)==dict(alpha2=57,beta2=62,gamma2=60)[name]
        base,factor=weights[name]
        for head,vals in groups:
            e=list(base)
            p2=z3=0
            for bit in head.split('*')[1:]:
                if bit=='Pi^2': p2+=1
                elif bit=='zeta3': z3+=1
                else:
                    op,_,exp=bit.partition('^')
                    e[names.index(op)]+=int(exp or 1)
            for line in vals.splitlines():
                h,g=(),()
                line=line.replace('1-z','A').replace('-z','B')
                c=factor*(1 if line[0]=='+' else -1)
                for bit in line[1:].split('*'):
                    if bit.startswith('H(') or bit.startswith('G('):
                        m=re.fullmatch(r'([HG])\(([AB0-9,]+),([yz])\)',bit)
                        assert m
                        op,w,endpoint=m.groups()
                        letters=tuple('01AB'.index(a) for a in w.split(','))
                        if op=='H':
                            assert not h and endpoint=='z'
                            h=letters
                            c*=(-1)**h.count(1)
                        else:
                            assert not g and endpoint=='y'
                            g=letters
                    else:
                        c*=Fraction(bit)
                assert (h,g) in reduction()[1]
                yield tuple(e),(h,g),Fraction(c),p2,z3

def compare():
    terms=list(interference())
    coeff=defaultdict(lambda:defaultdict(Fraction))
    for source,sign in [(terms,1),(g20(),-1)]:
        for e,word,c,p2,z3 in source:
            coeff[word,p2,z3][e]+=sign*c
    @lru_cache(None)
    def polynomial(e):
        # expand y^i w^j x^k (1-y)^l (1-w)^m (y+w)^n in Q[y,w]
        i,j,k,l,m,n=e
        p={(i,j):1}
        for r,factors in [(k,[(0,0,1),(1,0,-1),(0,1,-1)]),(l,[(0,0,1),(1,0,-1)]),
                          (m,[(0,0,1),(0,1,-1)]),(n,[(1,0,1),(0,1,1)])]:
            assert r>=0
            for _ in range(r):
                q=defaultdict(int)
                for (u,v),c in p.items():
                    for a,b,w in factors:q[u+a,v+b]+=w*c
                p=q
        return p
    # Columns reachable by iterating dlog residues on the tangential vector
    # y=s^2,w=s,s->0+. Swap both the coefficients and the GPL argument order.
    states,idx,mat=reduction()
    d=len(states)
    swap=[1,0,2,4,3,5,7]
    A=np.zeros((8,2*d,2*d),dtype=np.int64)
    for k,i,j,c in mat:
        A[k,i,j]+=c
        A[swap[k],i+d,j+d]+=c
    first=np.zeros(2*d,dtype=np.int64)
    first[0]=first[d]=1
    # For swapped F(w,y), G(-s²;s) grows like -log s. The nonzero
    # tangent constants are independent columns multiplying zeta2, zeta3.
    # See derivations/amplitude_qqg.md for inversion and shuffle formulae.
    tangents={ (3,):0,(0,3):1,(3,0):-1,(3,3):0,(0,0,3):0,
               (0,3,3):1,(3,0,3):-2,(3,3,0):1,(3,3,3):0}
    assert {g for h,g in states if not h and set(g)<={0,3} and 3 in g}==set(tangents)
    c2=np.zeros_like(first)
    c3=np.zeros_like(first)
    for g,tcoef in tangents.items():
        if tcoef:(c2 if len(g)==2 else c3)[idx[(),g]+d]=tcoef
    vec=[first,c2,c3]
    counts=[3]
    for level in range(4):
        batch=np.array(vec[-counts[-1]:]).T
        blocks=[a@batch for a in A]
        nxt=np.unique(np.hstack(blocks).T,axis=0)
        nxt=nxt[nxt.any(axis=1)]
        counts.append(len(nxt))
        vec.extend(nxt)
    V=np.array(vec,dtype=object).T
    # Exact arbitrary-size integer arithmetic, denominator 18 times
    # [y w x (1-y)(1-w)(y+w)]^3.
    rows=defaultdict(lambda:np.zeros(2*d,dtype=object))
    degree=0
    for (word,p2,z3),values in coeff.items():
        for e,c in values.items():
            assert (18*c).denominator==1
            for (u,v),num in polynomial(tuple(a+3 for a in e)).items():
                coeff_integer=num*int(18*c)
                rows[p2,z3,u,v][idx[word]]+=coeff_integer
                rows[p2,z3,v,u][idx[word]+d]+=coeff_integer
                degree=max(degree,u+v)
    test=np.array(list(rows.values()),dtype=object)@V
    stats=dict(helicity_terms=len(terms),G20_terms=len(g20()),rational_coefficients=len(coeff),
               max_degree=degree,polynomial_rows=len(rows),distinct_columns=counts,
               exact_zero_tests=int(test.size),discrepancies=int(np.count_nonzero(test)))
    return stats
if __name__=='__main__':
    stats=compare()
    print(stats)
    assert stats['discrepancies']==0
    (ROOT/'results'/'amplitude_qqg_helicity.json').write_text(json.dumps(stats,indent=2)+'\n')
