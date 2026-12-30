"""All coefficients through the finite part of the disk-inactive PP, Pgamma block."""
from v20pure import np,mp,mul,read,cauchy,ROOT,json,tree
from v20mixasym import parts
from functools import lru_cache
@lru_cache(None)
def angular():
    def f(b):
        q=2*b
        gg=mp.beta(1+q,q)-2*mp.beta(2+q,1+q)+mp.beta(3+q,2+q)
        g=lambda a:mp.exp(mp.euler*a*b)*mp.gamma(1+a*b)
        A=16**b
        C=2*b*A*gg
        Y=g(.5)*g(1)*g(-1.5)/(g(-.5)*g(-1)*g(1.5))
        return [2*(C+Y-A)]
    return cauchy(f)[0]
def folded(P):
    c=angular()
    return np.array([mul(c,P[:,0].mean(0)),mul(c/2,P[1,1])])
def poles(z):
    z=mp.mpf(str(z))
    U,V=[cauchy(lambda v:tree(z,v,k,True),n=16,dps=30,count=2)for k in [0,1]]
    A,B=U[0],U[1:].sum(0)
    h=(V-U)[:,1]
    pp=[2.5*A[0],4.5*A[1]+3*h[0]-157/12*A[0]]
    pg=[.5*B[0],.5*B[1]+h[1:].sum()-37/12*B[0]+8/3*A[0]]
    return np.array([pp,pg])
def highcheck():
    d={}
    for k,item in read('v20mixnine')['points'].items():
        pred=poles(float(k));x=item['raw_parts']
        actual=np.array([x['PP'][:2],x['Pgamma'][:2]])
        d[k]=dict(poles=pred.tolist(),difference=(actual-pred).tolist())
    return d
def calc(z,n=22):
    fn=ROOT/f'results/v20mixasym_order_{z}.json'
    if fn.exists():
        w=json.loads(fn.read_text(encoding='utf8'))
        if w['n']==n:return np.array(w['parts'])
    P=parts(z,n,3,1 if z<=.8 else -1)
    fn.write_text(json.dumps(dict(z=z,n=n,parts=P.tolist()),indent=1)+'\n',encoding='utf8')
    return P
def check(z):
    n=22;P=calc(z,n);v=folded(P)
    q=np.array(read('v20mixqmc'+(''if z==.5 else '_'+str(z))+'_17_18122')['replicas'])
    rows=np.array([q[:,:3,:8].sum((1,2)),q[:,3:5,:8].sum((1,2))])
    se=rows.std(1,ddof=1)/np.sqrt(len(q))
    delta=rows.mean(1)-v
    print(z,v,delta,se,flush=True)
    return dict(z=z,n=n,predicted=v.tolist(),mean=rows.mean(1).tolist(),se=se.tolist(),delta=delta.tolist())
if __name__=='__main__':
    zvals=(.25,.5,.75)
    result=dict(multiplier=angular().tolist(),points=[check(z)for z in zvals],high=highcheck())
    (ROOT/'results/v20mixface.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n',encoding='utf8')
