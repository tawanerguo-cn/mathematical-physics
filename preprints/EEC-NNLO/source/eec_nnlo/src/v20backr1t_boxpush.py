"""Prepare and push t in the one-mass collinear box with no angular truncation."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_box import *
from v20raypush import forward
from flint import fmpq_poly as Poly,fmpq_series as Series,ctx
import json,time
ctx.cap=max(ctx.cap,15)
masks=(12,6,10)
def inputs(n=''):
    return json.loads((results/f'v20backm1rv_box{n}.json').read_text(encoding='utf8'))['rows']
def prep(rows,N=5):
    out=defaultdict(lambda:defaultdict(Poly))
    for a,d,c,p,den,V in rows:
        index=next(i for i,m in enumerate(masks)if m not in (a,d))
        K=Set(connection(index,3))
        inv=Series((Poly(list(map(Q,den)))*Poly([1,1])).coeffs(),prec=N+1).inv()
        assert inv[0]
        u,y,t,h,r,s=p
        y-=int(index!=0);u-=1+int(index==0);t-=int(index!=1);h-=int(index!=2)
        for (i,j,l),q in V:
            if l>N:continue
            f,e=K.product([(T,t+j),(X,y+i),(P,-2-t-h-j-r-s),(QX,-2-u-y-i-r-s),
                     (smooth[0],r),(smooth[1],s)])
            out[index,c][e]+=Poly([Q(0)]*l+[f*Q(q)*inv[n]for n in range(N+1-l)])
    return {key:{k:Mat([[p[j],0,0,0]for j in range(N+1)])for k,p in tab.items()if p}for key,tab in out.items()}
def first(tables,q,N=5,show=False):
    for i in sorted({k[0]for k in tables}):
        L,E,V=setup(i,q,N,show=show)
        A=Set(E)
        for (index,c),t in sorted(tables.items()):
            if index!=i:continue
            U=forward(t,L,False)
            if show:
                print('pushed',i,c,len(U),flush=True)
                for f,j in A.lookup.items():
                    print(pp(f),min(k[j]for k in U),max(k[j]for k in U),flush=True)
            yield i,c,E,V,A,U,L
if __name__=='__main__':
    import sys
    tab=prep(inputs(sys.argv[1]if len(sys.argv)>1 else ''))
    print({k:len(v)for k,v in tab.items()})
    for a in first(tab,3,show=True):pass
