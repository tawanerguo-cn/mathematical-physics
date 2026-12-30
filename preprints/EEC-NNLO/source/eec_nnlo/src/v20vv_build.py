"""Construct exact GPL prefactors for all bare three-particle terms at a^3."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from time import perf_counter
from pathlib import Path
import gzip
import json
import amplitude_exact as ae
import amplitude_angle as angle
import amplitude_gpl as ggg
import amplitude_qqg as qqg
import v20vv_source as op

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT/'results'/'v20vv_gpl.json.gz'

def opname(word):
    return sum(1 if i<3 else op.decode(i)[2] for i in word)

def opbasis():
    used = {word for terms in op.projected_source().values() for e,word,*_ in terms}
    for n in range(4,0,-1):
        for w in list(used):
            if opname(w)==n:
                used.update(leaf for leaf,k,c in op.dlog(w))
    basis = sorted(used,key=lambda w:(opname(w),w))
    index = {v:i for i,v in enumerate(basis)}
    edges = defaultdict(int)
    for i,word in enumerate(basis):
        for tail,k,c in op.dlog(word):
            for j,f in enumerate(ggg.FACT[k]):
                edges[i,index[tail],j] += c*f
    return basis,index,[(i,j,k,c) for (i,j,k),c in edges.items() if c]

def summarize_terms(terms,index,edges):
    R = [defaultdict(dict) for _ in index]
    for e,word,c,k,l in terms:
        assert 2+sum(a*b[0] for a,b in zip(e,ggg.FACT))>=0
        dest = R[index[word]]
        for key,mon in ae.source(tuple(e)).items():
            if k or l:
                mon = {v[:6]+(k,l):q for v,q in mon.items()}
            ae.add(dest[key],mon,c)
    return ae.reduce_rows(R,edges)

def records(rows,index):
    P,Q0,Q1,Q2,Q3,Q4 = [[ae.canonical(v) for v in row] for row in rows]
    assert not any(Q0)
    for a,b in zip(Q3,Q4):
        assert set(a)==set(b)
        for key,(power,n,re,im) in a.items():
            assert b[key]==(power,n,re,tuple(-j for j in im))
    ans = []
    for row in (P,Q1,Q2,Q3):
        values = []
        for i,coeff in enumerate(row):
            for (k,l),val in sorted(coeff.items()):
                if row is not Q3:
                    assert not val[3]
                if val not in index:
                    index[val] = len(index)
                values.append([i,k,l,index[val]])
        ans.append(values)
    return ans

def make():
    t0 = perf_counter()
    co = {}
    bases = {}
    rows = []
    check = {}
    def save(name,power,out,basis,edges,r):
        assert all(i>j for i,j,k,v in edges)
        block = dict(basis=basis,edges=edges)
        if name in bases:
            assert bases[name]==block
        else:
            bases[name] = block
        rec = records(r,co)
        rows.append([name,power,out,rec])
    basis,idx,edges = opbasis()
    for (n,col),terms in sorted(op.projected_source().items()):
        save('operator',n-4,col,basis,edges,summarize_terms(terms,idx,edges))
        print(n-4,col,len(terms),len(co),round(perf_counter()-t0,2),flush=True)
    # G20 is the singlet, while A...F use 20 + 11 only. The R terms of the
    # matched antenna would double count the integrated subtraction.
    channels = ['S']+[ch+s for ch in 'ABCDEF' for s in ('20','11')]
    union = sorted(set().union(*(set(qqg.reduction(ch)[0]) for ch in channels)),
                   key=lambda w:(len(w[0])+len(w[1]),w))
    idx = {v:i for i,v in enumerate(union)}
    for ch in channels:
        check[ch] = angle.exact_projection(ch)
    for perm in permutations(range(3)):
        order = perm+tuple(k+3 for k in perm)
        edges = defaultdict(int)
        for w,i in idx.items():
            for tail,k,c in qqg.deltas(w):
                if k!=6:
                    for j,f in enumerate(ggg.FACT[order[k]]):
                        edges[i,idx[tail],j] += c*f
        edges = [(i,j,k,c) for (i,j,k),c in sorted(edges.items()) if c]
        for ch in 'SABCDEF':
            raw = ['S'] if ch=='S' else [ch+'20',ch+'11']
            terms = defaultdict(Q)
            for part in raw:
                for old,w,c,k,l in qqg.terms_for(part):
                    exp = [0]*6
                    for a,b in enumerate(order):
                        exp[b] = old[a]
                    terms[tuple(exp),w,k,l] += c
            inp = [(e,w,c,k,l) for (e,w,k,l),c in terms.items() if c]
            name = 'qqg'+''.join(map(str,perm))
            save(name,0,ch,union,edges,summarize_terms(inp,idx,edges))
        print(name,len(co),round(perf_counter()-t0,2),flush=True)
    save('ggg',0,'ggg',ggg.BASIS,ggg.A,ae.gluons())
    data = dict(coordinate='u=sqrt(z)/(1+sqrt(1-z))',parameter='b=-epsilon',
                order='row index: type, b power, channel, [P(T),Q1,Q2,Q3], Q4=conj(Q3), Q0=0',
                rational='(Re(u)+i Im(u))/(n u^a (u-1)^b (u+1)^c (1+u^2)^d) [a,b,c,d],n,Re,Im ascending',
                columns='basis index, power of pi^2, power of zeta3, rational index',
                operators='indices 0,1,2 are logs, others are 3+4*r+n-1 for Li_n(-ratio_r)',
                ratios=op.RATIOS,bases=bases,rows=rows,coefficients=list(co),projection=check)
    raw = json.dumps(data,separators=(',',':'),default=int).encode()
    DEST.write_bytes(gzip.compress(raw,mtime=0))
    print('bytes',len(raw),DEST.stat().st_size,'functions',len(co),'blocks',len(rows),
          'terms',sum(len(row) for *_,rec in rows for row in rec),round(perf_counter()-t0,2))

if __name__=='__main__':
    make()
