"""SS compact projected polynomials in a rational tensor-product chart."""
import numpy as np
from v20ab_ssbasis import *
from v20ab_rrfan import F as Weight,standard,refine,det,order,dot
from itertools import product
from functools import lru_cache
def charts(high=False):
    I=standard(4)
    one=Weight(((0,)*4,))
    G,J,T,L=[Weight((v,)) for v in I]
    for b,c in product(range(2),repeat=2):
        k=(b,c)
        t,s=(one,T) if b else (T,one)
        l,h=(one,L) if c else (L,one)
        E=t*G+h*(one if high else G*s+J)
        V=t*(G+J)+l if high else t+l
        Md=t*(G+J+l) if high else t
        Me=t+h
        U=G*t*t
        a=t*(G+J)
        if high:
            Co=Md**2+h*t*Md+h*s*a
            vals=dict(a=t/E,b=a*a/U/V,D=U*V/Md**2,EE=t*E/Me**2,op=U*V*t*E/Co**2)
            ff=(E,V,Md,Me,Co,G+J)
            perm={(0,1):(1,2,3,0,5,4),(1,0):(0,3,5,1,2,4)}
            fns=[ff[i].num for i in perm.get((b,c),range(6))]
        else:
            vals=dict(a=a*a/t/E,b=t*t/U/V,D=U*V/Md**2,EE=t*E/Me**2,op=U*V*t*E/(Md*Me)**2)
            fns=[E.num,V.num,Me.num,a.num]
        cones=[I]
        for f in fns:
            cones=[C for M in cones for C in refine(f,M)]
        for M in cones:
            yield k,dict(M=M,chi={k:[v.val(m) for m in M] for k,v in vals.items()},mass=[U.val(m) for m in M])
def mapped(poly,i,bd):
    v=[g,r,t,l][i]
    if i==0:P,Q=g*(1-g),1+g
    else:P,Q=(1 if bd else v),1+v
    n=int(poly.degrees()[i])
    raw=[{} for j in range(n+1)]
    for inds,c in poly.terms():
        k=int(inds[i])
        raw[k][inds[:i]+(0,)+inds[i+1:]]=c
    return sum(R.from_dict(d)*P**j*Q**(n-j) for j,d in enumerate(raw) if d)
def generate(high=False):
    p=extract()
    out={}
    for k,(f,den,Q) in p.items():
        st=time.time()
        f1=mapped(mapped(f,0,0),1,high)
        vals={}
        for b in range(2):
            f2=mapped(f1,2,b)
            for c in range(2):
                v=mapped(f2,3,c)
                table=np.array([(*a,float(i)) for a,i in v.terms()],np.float64)
                vals[b,c]=table
                print(k,b,c,len(v),v.degrees(),int(max(abs(table[:,-1]))).bit_length(),round(time.time()-st,2),flush=True)
        out[k]=dict(data=vals,den=den,Q=Q,generators=tuple(map(int,f.degrees())))
    return out
def save(high=False):
    p=generate(high)
    data={}
    meta={}
    for k,info in p.items():
        for (a,b),v in info.pop('data').items():data[k+str(a)+str(b)]=v
        meta[k]=info
    name='v20ab_sspoly'+('H' if high else '')
    np.savez_compressed(ROOT/f'build/{name}.npz',**data)
    (ROOT/f'build/{name}.json').write_text(json.dumps(meta),encoding='utf-8')
if __name__=='__main__':
    import sys
    for k,e in charts('--high' in sys.argv):print(k,e['M'])
    if '--save' in sys.argv:save('--high' in sys.argv)
