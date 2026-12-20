"""Replay both physical-word contractions without any build directory caches."""
from v20jetdbl_general_quad import *
import v20jetdbl_general as gen
archive=results/'v20jetdbl_general_certificate.json.gz'

def make():
    L,C,Z,h,m=load(sample)
    linear=dict(m=m,roots=list(map(str,roots(L))),D0=pack(L.D0),D1=pack(L.D1),P1=pack(L.P1),
                r1=L.r1,h=pack(h),M=list(map(pack,L.M)),C=pack(C),N=Z.N)
    F,M,C,Z=cached()
    y,h,a=primitive()
    quad=dict(F=[list(map(str,f.coeffs()))for f in F],M=list(map(pack,M)),C=pack(C),N=Z.N,
              head=list(map(pack,h)),const=pack(y),alpha=a)
    with gzip.GzipFile(archive,'wb',mtime=0)as f:
        f.write(json.dumps([linear,quad],separators=(',',':')).encode('ascii'))

def compare(values,name,n,r):
    ref=json.loads((results/(name+'.json')).read_text(encoding='utf8'))
    assert all(r[k]==ref[k]for k in ('roots','active','crossing_checks','words'))
    assert all(not sy.expand(v-sy.sympify(u))for v,u in zip(values,ref['raw'],strict=True))
    V=normalise(values,n)
    assert all(not sy.expand(v-sy.sympify(ref['b'].get(str(k),'0')))for k,v in V.items())
    assert all(int(k)in V for k in ref['b'])
    print(name,r,'verified')

def replay():
    with gzip.open(archive,'rt',encoding='ascii')as f:u,v=json.load(f)
    M=list(map(unpack,u['M']))
    L=SimpleNamespace(M=M,s=len(M),n=M[0].nrows(),root_values=tuple(map(Q,u['roots'])),
            D0=unpack(u['D0']),D1=unpack(u['D1']),P1=unpack(u['P1']),r1=u['r1'])
    report={}
    V=gen.close(L,unpack(u['C']),mzv(u['N']),unpack(u['h']),u['m'],details=report)
    compare(V,'v20jetdbl_general_jr',5,report)
    F=[Poly(list(map(Q,row)))for row in v['F']]
    W=unpack(v['const']),list(map(unpack,v['head'])),v['alpha']
    report={}
    V=solve(F,list(map(unpack,v['M'])),unpack(v['C']),mzv(v['N']),W,details=report)
    compare(V,'v20jetdbl_general_quad0_0',6,report)

if __name__=='__main__':
    import sys
    if '--make' in sys.argv:make()
    replay()

