"""Check all sector exponents. Flag possible formal poles before cancellations."""
import numpy as np
from v4r_fan import factor_vectors,ROOT,json,write
from collections import Counter
def lowest(xs):return next(i for i,x in enumerate(xs) if x)
def summary(visit=None):
    factors=factor_vectors()
    tab=json.loads((ROOT/'results/v4r_sector.json').read_text())['pairs']
    slopes=np.array([2,2,2,2,1,0,0,0,1,0,0,0,0,0,0])
    out={}
    for tag,part in tab.items():
        u,v,d1,d2=part['parents']
        shifts=[]
        poles=[]
        for (a,b,c,m,t,g,k,j,l,o),num,den in part['rows']:
            # Twice the exponents at h=1, plus twice the Jacobian column to get 2*index.
            shifts.append([4+2*(a+c+l),2+2*m,4+2*(b+c+j-l),2+2*(t+j),2*g,2*l,2*(j-l),1+j,2*k+j-2,-2*u,-2*v,-2*d1,-2*d2,-2-j,2])
            poles.append(lowest(den)-lowest(num)-int(k+j==0))
        shifts=np.array(shifts)
        poles=np.array(poles)
        tables=[]
        for e,f in part['axes']:
            mat=factors[f'{e},{f}'].transpose(1,0,2).reshape(15,-1)
            A=(shifts@mat).reshape(len(shifts),-1,5)
            D=slopes@mat
            assert np.all((D>0)|((shifts@mat).min(axis=0)>0))
            pick=(A<=0)&(A%2==0)
            depth=pick.sum(axis=2)+poles[:,None]
            if visit is not None:
                for ir,sec in zip(*np.where(depth==5)):
                    visit(tag,part,ir,e,f,factors[f'{e},{f}'][sec],tuple(map(int,-A[ir,sec]//2)),tuple(map(int,D.reshape(-1,5)[sec])))
            hist=Counter(map(int,depth.ravel()))
            tables.append(dict(axes=[e,f],count=depth.size,min_index2=int(A.min()),max_derivative=int((-A*pick).max()//2),max_pole=int(depth.max()),hist=sorted(hist.items())))
        out[tag]=tables
    return out
if __name__=='__main__':
    d=summary()
    print('rows',sum(s['count'] for t in d.values() for s in t))
    print('pole',max(s['max_pole'] for t in d.values() for s in t),'minindex2',min(s['min_index2'] for t in d.values() for s in t))
    write('v4r_orders.json',d)
