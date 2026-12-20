"""Color metric by independent Fierz reductions, 4D currents and archive checks."""
from pure5_bg import *
from pure5_archive import kernels,evaluate,DIGEST
import sympy as s
import json

def color():
    N=s.Symbol('N');C=(N**2-1)/(2*N)
    def metric(a,b):
        word=a+b[::-1]
        m=0
        for bits in product((0,1),repeat=3):
            ids=list(range(6))
            def join(i,j):
                x,y=ids[i%6],ids[j%6]
                ids[:]=[y if v==x else v for v in ids]
            for k,u in enumerate(bits,2):
                i,j=[t for t,h in enumerate(word) if h==k]
                if u:join(i,i+1);join(j,j+1)
                else:join(i,j+1);join(j,i+1)
            m+=(-1)**sum(bits)*N**(len(set(ids))-1-sum(bits))/8
        return m
    weights=[]
    for a in orders:
        row=[]
        for b in orders:
            m=metric(a,b)
            n=sum(b.index(i)<b.index(j) for i,j in combinations(a,2))
            assert s.cancel(m-C*(N**2*int(a==b)-n+1+N**(-2))/4)==0
            row.append(str(s.factor(m)))
        weights.append(row)
    return weights

def run():
    K,_=kernels();mt=color()
    report={'archive':DIGEST,'orders':[''.join(str(j+1) for j in k) for k in orders],
            'metric':mt,'scale':'dPi5=(16pi^2)^3 dPhi5/Phi2','events':[]}
    maxerr={'ward':0,'archive_vs_BG':0,'fortran_vs_BG':0,'weighted':0}
    pts=np.array([sample(i) for i in range(10,22)])
    y=np.stack([2*(p*eta)@p.T for p in pts],axis=-1)
    ans=[]
    for tup in orders:
        perm=[0,1,*tup]
        ans.append(evaluate(K,y[perm][:,perm]))
    arch=np.transpose(np.array(ans),(2,0,1))
    for seed,p,ref in zip(range(10,22),pts,arch):
        G,ward=gram(p)
        expected=antenna(G)/8
        D,P,Q=ref.sum(axis=0)
        Q/=6
        cas=np.array([Q/24,(P-3*Q)/48,(D-P+2*Q)/96])
        def delta(x,y):return float(np.max(abs(x-y)/(1+abs(y))))
        errors=dict(ward=float(ward),archive_vs_BG=delta(ref,expected),weighted=0.)
        if (ROOT/'build/nsref/rv.so').exists():errors['fortran_vs_BG']=delta(source(p),expected)
        for N in [2,3,4,7]:
            C=(N**2-1)/(2*N)
            mat=np.array([[float(s.sympify(v,locals={'N':s.Integer(N)})) for v in row] for row in mt])
            direct=(mat*G).sum()/192
            val=cas@np.array([C**3,C**2*N,C*N*N])
            errors['weighted']=max(errors['weighted'],delta(val,direct))
        for key,v in errors.items():maxerr[key]=max(maxerr[key],v)
        report['events'].append(dict(seed=seed,p=p.tolist(),archive=ref.tolist(),gram=G.tolist(),cas=cas.tolist(),errors=errors))
    if not (ROOT/'build/nsref/rv.so').exists():maxerr.pop('fortran_vs_BG')
    report['maxerr']=maxerr
    print(maxerr)
    (ROOT/'results/pure5_check.json').write_text(json.dumps(report,indent=1)+'\n')
    assert max(maxerr.values())<1e-8

if __name__=='__main__':run()
