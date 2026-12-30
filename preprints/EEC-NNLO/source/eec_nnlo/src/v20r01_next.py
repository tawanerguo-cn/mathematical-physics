"""Generate one prescribed positive z exponent of the RV 01 lane.  The
azimuth and polar weights are combined before multiplying the large exact
polynomials.  No lower z orders are integrated again."""
from v20rfguard import guard
import os
if __name__=='__main__':guard(min(940,int(os.environ.get('NEXT_LIMIT','940'))))
from v20r01_front import (den_series,polar,x,y,m,t,b,l,r,G,D,one,zero,fac,comb,
                         prod,defaultdict,binom,rising,save_lines,folder,packed,selected,unpack)
from v20r01_source import rows
from v20r01_project import project,join,reduce,pack,load
from functools import lru_cache
import json,time,sys

def path(n):return folder(f'next{n}')
@lru_cache(None)
def weights(n,A,q,j):
    """Remaining azimuthal weight for G^q D^j at order n."""
    T=defaultdict(lambda:zero)
    for i in range(j//2+1):
        f=fac(j)//fac(j-2*i)//fac(i)
        R0=(1-2*t)**(j-2*i)*f*rising(b+1+i,n+A+1-i)
        for a in range(n-q-j+i+1):
            B0=R0*binom(b+j-i,a)
            for h in range(n-q-j+i-a+1):
                if h and not j:continue
                v=n-q-j+i-a-h
                z=comb(j+h-1,h)if h else 1
                T[q+a,q+a+j+h,j-i-a,i,i,0]+=B0*binom(b+i,v)*((-1)**v*z)
    # First collect to a single rational monomial times a polynomial.
    low=tuple(map(min,zip(*T)))
    U=sum((u*prod(z**(i-k)for z,i,k in zip((x,y,m,t,1-t,x+y),a,low)if i>k)
           for a,u in T.items()),zero)
    return low,U
@lru_cache(4096)
def lift(e):
    return prod((z**j for z,j in zip((x,y,m,t,1-t,x+y),e)if j),start=one)
def coefficient(g,E,N,I,n,color=None,split=unpack,integrate=polar):
    ds,sw,T=den_series(E,N,I,g,n,color,split)
    blocks=defaultdict(list)
    for (c,q,j,H),F in T.items():
        if not F:continue
        a,W=weights(n,E.count(3),int(q),int(j))
        d=tuple(sum(u*e[0][h]for u,e in zip(H,ds))for h in range(11))
        L=tuple(p-w for p,w in zip(d,a))
        blocks[c,d[6:]].append((L,F,W))
    T.clear()
    for c,d in list(blocks):
        vals=blocks.pop((c,d))
        a=tuple(map(max,zip(*(e[0]for e in vals))))
        Y=sum((F*(W*lift(tuple(i-j for i,j in zip(a,L))))for L,F,W in vals),zero)
        if not Y:continue
        if sw:Y=Y.compose(y,x,t,r,l,b,G,D)
        U,V=(a[1],a[0])if sw else a[:2]
        X,Y0=(d[1],d[0])if sw else d[:2]
        key=c,n,U,V,a[2],a[5],X,Y0,*d[2:]
        h,W=integrate(Y,a)
        if W:yield key,a[3],a[4],h,W
        del Y,W,vals

def store(g,i,E,N,I,low,n,suffix='.part'):
    p=path(n)/f'f{g}.gz'
    if p.is_file():return
    tic=time.monotonic()
    source=folder(n)/f's{g}.gz'
    if not source.is_file():
        tmp=source.with_suffix(suffix)
        save_lines(tmp,rows(g,i,E,N,I,low,n));tmp.replace(source)
    def entries():
        yield [g,n]
        for k,a,d,h,F in coefficient(g,E,N,I,n):
            yield [list(map(int,k)),int(a),int(d),int(h),[(packed(p[:2]+p[3:6]),str(v))for p,v in F.terms()]]
    tmp=p.with_suffix(suffix)
    save_lines(tmp,entries());tmp.replace(p)
    lift.cache_clear()
    print('z',n,'family',g,p.stat().st_size,round(time.monotonic()-tic,2),flush=True)
def run(n,groups=(),batch=16,writer=store):
    data=list(selected())
    tic=time.monotonic()
    Z=defaultdict(lambda:None)
    for j in range(0,len(data),batch):
        block=data[j:j+batch]
        p=path(n)/f'alpha{batch}_{j}.gz'
        if groups:
            for v in block:
                if v[0]in groups:writer(*v,n)
            continue
        if not p.is_file():
            for v in block:writer(*v,n)
            tmp=p.with_suffix('.part')
            save_lines(tmp,pack(project(block,n,path(n))))
            tmp.replace(p)
        for k,V in load(p):Z[k]=join(Z[k],V)
        print('alpha',j,round(time.monotonic()-tic,2),flush=True)
    if groups:return
    Z={k:reduce(v)for k,v in Z.items()if v}
    save_lines(path(n)/'alpha.gz',pack(Z))
    from v20r01_reduce import xstage,Pstage
    from v20r01_sum import answer
    from v20input import results
    A=defaultdict(dict)
    for (c,k,i),v in Z.items():A[c,k][i]=v
    V=[((c,k,j,i),w) for (c,k),T in A.items()for (j,i),w in Pstage(xstage(T)).items()]
    save_lines(path(n)/'coeff.gz',([k,list(map(str,z.u.coeffs())),list(map(str,z.v.coeffs()))]for k,z in V))
    assert min(v.val()for k,v in V)>=-2
    # The coefficient of the double logarithm only needs weight <= 3.
    table=answer(V,top=-2)
    obj=dict(scope='RV01, all 240 rays. Born-normalized dz a^3, b=-epsilon, strip z^(n+2b), no UV.',
             keys=['color','n','delta_power','b_power','coefficient'],n=n,terms=table,highest_b=-2)
    (results/f'v20r01_next{n}_poles.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    print('n',n,table,flush=True)
    table0=answer(V)
    assert [t for t in table0 if t[3]<=-2]==table
    obj.update(highest_b=0,terms=table0)
    (results/f'v20r01_next{n}.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
def tail(n):
    data=list(selected())
    for i in range(len(data)-1,7,-1):
        if (path(n)/f'f{data[i][0]}.gz').exists():continue
        if (path(n)/f'f{data[i-8][0]}.gz').exists():break
        store(*data[i],n,suffix='.tail')
if __name__=='__main__':
    if '--tail' in sys.argv:tail(int(sys.argv[1]))
    else:
        n=int(sys.argv[1])
        run(n,list(map(int,sys.argv[2:])),batch=8 if n>=2 else 16)
