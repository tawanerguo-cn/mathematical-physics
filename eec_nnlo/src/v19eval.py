"""Partial RR result: D + col(S-O) + both second angular projections.
Bare RR below b^-3 requires additional terms. Only for z in (0,1)."""
import argparse
from v19insert import val,names,mp,projection,moment
from v19col import col
from v19extend import val2,extra
def evaluate(x,n=30,r='.024',N=92):
    if x!='C' and not 0<mp.mpf(x)<1:raise ValueError('open angle or C')
    assert n>8 and not n%2
    R=[]
    for j in range(n//2+1):
        b=mp.mpf(r)*mp.expjpi(mp.mpf(2*j)/n)
        m=moment(b,N,extra) if x=='C' else projection(mp.mpf(x),-b)
        D=val(b,m)[0];C=col(b,m);J=val2(b,m)
        R.append((b,[d+c+b*b*t for d,c,t in zip(D,C,J)]))
    return [[mp.fsum((1 if j in (0,n//2)else 2)*(v[c]/b**k).real for j,(b,v)in enumerate(R))/n for k in range(5)]for c in range(5)]
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('points',nargs='+');ap.add_argument('--nc',type=int,default=3);ap.add_argument('--nf',type=int,default=5)
    args=ap.parse_args();mp.dps=42
    N=args.nc;F=mp.mpf(N*N-1)/(2*N);f=mp.mpf(args.nf)/2
    print('Born CDR b=-eps, D + col(S-O) + angular flags. Full bare RR only at -4,-3. Physical C(z) unavailable.')
    for x in args.points:
        y=evaluate(x)
        print(x,'b^-4 ... b^0')
        for k,row in zip(names,y):print(k,*[mp.nstr(t,12)for t in row])
        print('Nc=%d nf=%d'%(N,args.nf),*[mp.nstr(F*mp.fdot([F*F,F*N,N*N,F*f,N*f],row),12) for row in zip(*y)])
