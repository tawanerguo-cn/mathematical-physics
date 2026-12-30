"""Preparation and compact checkpoints for the last univariate polynomial connection."""
from v20jetdbl_general_prepare import *
from flint import fmpq_poly as Poly
from math import prod
def poly(f,j):
    a=[0]*(deg(f)[j]+1)
    for m,v in f:a[m[j]]+=int(v)
    return Poly(a)
def source(mode=0,col=0):
    from v20jetF13_six import setup
    H,_,order=setup(mode,col)
    Z=mzv(6);C=Z.base
    for k,x in enumerate(order[:-1]):
        L=Stage(H,order[k:])
        if k<4:H,C=L.advance(C,Z,False)
        else:H,C=L.connection(),L.boundary(C,Z)
    return H,C,Z,order[-1]
def checkpoint(mode=0,col=0):
    H,C,Z,j=source(mode,col)
    data=dict(F=[list(map(int,poly(f,j).coeffs()))for f in sorted(H)],M=[pack(H[f])for f in sorted(H)],C=pack(C),N=Z.N)
    print(data['F'],'dim',C.nrows(),flush=True)
    path=root/f'build/v20jetdbl_general_mode{mode}_{col}.gz'
    with gzip.open(path,'wt',encoding='utf8')as f:json.dump(data,f,separators=(',',':'))
def cached(mode=0,col=0):
    path=root/f'build/v20jetdbl_general_mode{mode}_{col}.gz'
    with gzip.open(path,'rt',encoding='utf8')as f:data=json.load(f)
    return list(map(Poly,data['F'])),list(map(unpack,data['M'])),unpack(data['C']),mzv(data['N'])
def raw(mode=0,col=0):
    from v20jetF13_cache import read
    return read(f'v20jetF13s_{mode}_{col}_5')
if __name__=='__main__':checkpoint()
