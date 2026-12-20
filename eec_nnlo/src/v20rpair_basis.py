"""The two universal tables of the final A simple poles."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_proj import *
from v20jpent_finala import partial
@lru_cache(None)
def table(sev):
    I=small(sev)
    M={}
    for i in range(3):
        for k in range(I.n):
            M[i,k]=tuple(s.expand(sum(c*s.Rational(str(v[k,0]))for c,v in col.items()))for col in I.W[i])
    return M
def write():
    tables={};tot={}
    for sev in (0,1):
        D=table(sev)
        M=[set()for _ in range(5)]
        for row in D.values():
            for j,v in enumerate(row):
                for z in s.Add.make_args(v):
                    if z:M[j].add(str(z.as_coeff_Mul()[1]))
        print(sev,len(D),list(map(sorted,M)))
        tot[str(4+sev)]=list(map(sorted,M))
        tables[str(4+sev)]={f'{i} {k}':list(map(str,row))for (i,k),row in D.items()}
    meta=dict(measure='b int dA/(A-r_i)',roots=['0','-1','1'],columns='b^0 to b^4',
              chart='d=4 or d=5',monomials=tot,rows=tables)
    (results/'v20rpair_basis.json').write_text(json.dumps(meta,indent=1)+'\n',encoding='utf8')
@lru_cache(None)
def saved(sev):
    D=json.loads((results/'v20rpair_basis.json').read_text())['rows'][str(4+sev)]
    return {tuple(map(int,k.split())):tuple(map(s.sympify,v))for k,v in D.items()}
def act(n,T,sev,use_table=True):
    W=saved(sev) if use_table else table(sev)
    coeff=defaultdict(lambda:Q(0))
    for (p,k),v in T.items():
        M={str(P[i]):u for i,u in p}
        powers=tuple(M.get(x,0)for x in ('a','a + 1','a - 1'))+(0,)
        assert set(M).issubset({'a','a + 1','a - 1'}) and set(powers).issubset({0,-1})
        for (i,t),x in partial(powers).items():
            assert t==-1
            for j,q in enumerate(v.coeffs()):
                if q:coeff[i,k,j-3]+=q*x
    out=defaultdict(list)
    for (i,k,v),r in coeff.items():
        assert v>=0
        for t,x in enumerate(W[i,k]):
            if x and r and v+t<=4:out[v+t-6].append(s.Rational(str(r))*x)
    return norm(n,sev,{k:s.Add(*out[k])for k in range(-6,-1)})
def local(n,c):
    paths=[build/f'v20rpair_{x}{n}_{c}.{ext}'for x,ext in [('proj','txt'),('orbit','out')]]
    return next((p for p in paths if p.exists()),None)
def store_jets(n,cols):
    from hashlib import sha256
    import gzip
    file=results/f'v20rpair_terminal{n}.json.gz'
    items={}
    if file.exists():items=json.loads(gzip.decompress(file.read_bytes()))['data']
    for c in cols:
        p=local(n,c)
        if p is None:
            assert str(c)in items
            continue
        raw=p.read_bytes()
        items[str(c)]={'source':p.name,'sha256':sha256(raw).hexdigest(),'table':raw.decode('ascii')}
    obj={'N':n,'definition':'Each text table starts with B and M. A jet row d,k,e0,e+,e-,q0,...,q4 means q_j/(B M^j * 2520 * 32 * (N-1)!^2), d=0/1 denoting four/five variables, and powers on a,a+1,a-1. k labels a terminal basis component.','data':items}
    file.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
    return file
@lru_cache(None)
def archived(n):
    import gzip
    raw=gzip.decompress((results/f'v20rpair_terminal{n}.json.gz').read_bytes())
    return json.loads(raw)['data']
def read_jets(n,c):
    from hashlib import sha256
    import io
    D=archived(n)[str(c)];raw=D['table']
    assert sha256(raw.encode('ascii')).hexdigest()==D['sha256']
    class Reader:
        def open(self,*args,**kwargs):return io.StringIO(raw)
    return parse(n,Reader())
def audit(n,c):
    for sev,T in enumerate(read_jets(n,c)):
        if not T:continue
        y=act(n,T,sev)
        file=results/f'v20rpair_pole{n}_{c}_{sev}.json'
        ref=json.loads(file.read_text())
        assert all(not s.expand(v-s.sympify(ref[str(k)]))for k,v in y.items())
        print('basis verified',n,c,sev,len(T))
if __name__=='__main__':
    cols=tuple(int(c)for c in sys.argv[1:]if c!='--audit')
    if '--audit'not in sys.argv:
        write()
        if cols:store_jets(4,cols)
    for c in cols:audit(4,c)
