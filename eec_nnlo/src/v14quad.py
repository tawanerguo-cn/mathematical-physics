from v13tree import *
import subprocess,ctypes as ct
@lru_cache(None)
def setup():
    out=root/'build/quad14.so'
    subprocess.run(['g++','-O3','-fPIC','-shared',str(root/'src/v14quad.cpp'),'-o',str(out)],check=True)
    f=ct.CDLL(str(out)).project
    f.restype=None
    v=ct.c_void_p;i=ct.c_int
    f.argtypes=[v,v,i,v,v,v,v,v,i,v]
    t=five()
    assert t.mon.shape[1]<=1024 and t.mon.max()<=5
    # Recover the common denominator of the exact rational trace table.
    from flint import fmpq
    from math import lcm
    def cleared(w):
        q=fmpq(float(w).as_integer_ratio()[0],float(w).as_integer_ratio()[1])
        from fractions import Fraction
        z=Fraction(int(q.p),int(q.q)).limit_denominator(1000000)
        return z.denominator
    d=lcm(*(cleared(w)for w in set(t.p.data)))
    assert d<10**8 and np.max(abs(t.p.data*d))<2**45
    assert np.max(abs(t.p.data*d-np.rint(t.p.data*d)))<1.e-6
    arrays=[np.ascontiguousarray(u,np.int32) for u in (t.mon,t.p.indptr,t.p.indices,t.den,t.proj.argmax(0))]
    arrays.insert(3,np.rint(t.p.data*d).astype(np.int64))
    return f,d,arrays
def quad(s):
    f,d,arr=setup()
    p=five()
    t=np.ascontiguousarray(s[p.idx],dtype=R)
    u=np.zeros(5,R)
    a,b,c,e,g,h=[k.ctypes.data for k in arr]
    f(t.ctypes.data,a,p.mon.shape[1],b,c,e,g,h,len(p.den),u.ctypes.data)
    return u/d
def verify():
    t=five()
    _,d,(mon,ptr,ind,num,den,tag)=setup()
    a=defaultdict(lambda:C.constant(0))
    for src in ('RRg','RRq','RRi'):
        for c,u,ext,p in rrblocks(src):
            if u(0):a[c,tuple(sorted(ext))]+=p*u(0)/12
    n=0
    for i,(c,E,p) in enumerate((c,E,p) for (c,E),p in a.items() if p):
        assert cols[tag[i]]==c and list(den[i])==list(E)+[0]*(6-len(E))
        row={tuple(mon[:,ind[j]]):int(num[j]) for j in range(ptr[i],ptr[i+1])}
        for m,w in p.terms():
            assert row.pop(m)==d*w
            n+=1
        assert not row
    assert n==len(num) and i+1==len(den)
    return dict(rows=i+1,terms=n,denominator=d,monomials=mon.shape[1])
if __name__=='__main__':
    import json
    a=verify();print(a)
    (root/'results/v14quad.json').write_text(json.dumps(a,indent=1)+'\n')
