"""Extract the 3 pure-gluon antennae only, from the pinned source."""
from nsref_kernel import statements,assign,DIGEST,ROOT
import re,json,tarfile,hashlib
from itertools import combinations
from collections import Counter
import numpy as np
from pure5_bg import orders,pairs,dot

names=['a345','a345p','a345q']
def archive():
    path=ROOT/'refs/reference/eerad.tar.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==DIGEST
    with tarfile.open(path) as tf:
        def raw(name):
            fn,=[x for x in tf.getnames() if x.endswith('/src/Zqq/'+name+'.f')]
            return tf.extractfile(fn).read().decode()
        src=raw('treeZQ')
        sig=statements(raw('sigZQ'),'sig5zq')
    return src,sig

def kernels():
    src,sig=archive()
    out=[]
    for name in names:
        body=statements(src,name)
        key='a345' if name=='a345' else 'wt'
        for r in body:
            if re.match(r'y\d+=',r):
                a,b=r.split('=')
                assert b=='+'.join(['y'+u+v for u,v in combinations(a[1:],2)])
        s=assign(body,key)
        assert s[0]=='0'
        norm=8 if key=='a345' else 1
        if norm==8:assert s.pop()=='a345/8'
        else:assert assign(body,name)==['wt']
        rows=[]
        for r in s[1:]:
            assert r.startswith(key+'+')
            f=r[len(key)+1:]
            m=re.fullmatch(r'((?:y\d+\*\*\(-[12]\)\*)+)\((.*)\)',f)
            assert m,f
            den=tuple((k,int(n)) for k,n in re.findall(r'y(\d+)\*\*\(-(\d)\)',m[1]))
            num=[]
            for term in re.findall(r'[+-]?[^+-]+',m[2]):
                c,*v=re.split(r'\*(?!\*)(?<!\*\*)',term)
                c=(-1 if c.startswith('-') else 1) if 'y' in c else int(c)
                multi=tuple((w,int(n or 1)) for w,n in re.findall(r'y(\d+)(?:\*\*(\d+))?',term))
                assert sum(t for k,t in multi)==sum(t for k,t in den)-2,(term,den)
                num.append((c,multi))
            rows.append((den,num))
        out.append((norm,rows))
    sig5=assign(sig,'sig5zq')[0]
    assert sig5.startswith('cflo*(as/2/pi)**3/4/6*(6*cn**2*tt0-6*tt2+tt4split+1/cn**2*tt4)')
    return out,sig5
def evaluate(kernels,inv):
    cache={}
    def y(label):
        if label not in cache:cache[label]=sum(inv[int(i)-1,int(j)-1] for i,j in combinations(label,2))
        return cache[label]
    def poly(v):
        f=1
        for k,n in v:f=f*y(k)**n
        return f
    ans=[]
    for norm,rows in kernels:
        ans.append(sum(sum(c*poly(m) for c,m in num)/poly(den) for den,num in rows)/norm)
    return ans

def casimirs(K,inv):
    """Four-dimensional raw RR kernel with dPi5. Inputs inv[i,j]=s_ij.
    Fractions, mpf and floats supported. No integrable limit is implied.
    """
    d=p=0
    for i,word in enumerate(orders):
        indices=[0,1,*word]
        a,b,c=evaluate(K,inv[indices][:,indices])
        d+=a;p+=b
        if not i:q=c
    return q/24,(p-3*q)/48,(d-p+2*q)/96

def selected(kernels):
    return [(n,[(d,v) for d,v in r if all(i in ['345','1345','2345'] for i,t in d)]) for n,r in kernels]

if __name__=='__main__':
    K,sig=kernels()
    print(sig)
    rec=dict(sha256=DIGEST,source='src/Zqq/treeZQ.f',sig5zq=sig,sector=['345','1345','2345'],keys=names)
    rec['stats']=[dict(blocks=len(rows),num_monomials=sum(len(v) for d,v in rows),scale_den=n) for n,rows in K]
    print(rec['stats'])
    rec['selected']=selected(K)
    print([len(r) for n,r in rec['selected']])
    (ROOT/'results/pure5_archive.json').write_text(json.dumps(rec,separators=(',',':'))+'\n')
