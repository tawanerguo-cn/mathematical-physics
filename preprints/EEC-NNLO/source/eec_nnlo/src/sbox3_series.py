"""All qqgg RV singlet pairs. Common pole regulator and loop parameter moments."""
from sbox3 import P,read as coeffs,C,ROOT
from poly_rr3 import F,gfun,mp,beta,comb,dump,transform,reduce_pair,evaluate,read
from poly_v3 import kernel_poly
from math import prod
from collections import Counter
import sys,time,json
def harmonic(n):return sum(F(1,i) for i in range(1,n+1))
def kernels(J):
    v,e,r,u=[P[k] for k in 'veru']
    def log(a):return -sum((1-a)**j*F(1,j) for j in range(1,J+1))
    def li(a,b):
        return (b-a)*sum((1-a)**i*(1-b)**(j-i)*F(1,j+1)*(harmonic(j+1)-harmonic(i))
              for j in range(J) for i in range(j+1))
    def linear(a,b,n):
        return -b*sum((1-a)**i*(1-b)**(j-i)*comb(j,i)*beta(i+n+1,j-i+1)
              for j in range(J) for i in range(j+1))
    I=-kernel_poly(v,e,None,J)[0]
    f={'one':1,'I':I,'E':-li(v,r)-li(v,u)-li(1,r)-li(1,u)+li(v,r*u)-(log(r)-log(u))**2/2}
    for k in 'ru':
        t=P[k]
        f['B'+k]=-li(v,t)-li(1,t)-(log(e)-log(t))**2/2+(log(e)-log(v))*log(e)/2+((e-v-1)/2+v*gfun(t,J))*I
        for m,b in [('v',v),('w',1)]:
            for n in range(2):f['L'+str(n)+k+m]=linear(t,b,n)
    for k in 'veru':f['ln'+k]=log(P[k])
    f['lnw']=0
    return f
def regulated(L,J):
    d=coeffs()
    powers=Counter()
    for p,h in d.values():powers |= h
    del powers['w']
    f=kernels(J)
    ans=C.constant(0)
    for k,(p,h) in d.items():
        if not f[k]:continue
        a=p*f[k]
        for r,n in (powers-h).items():a*=P[r]**n
        ans+=a
    for r,n in powers.items():ans*=gfun(P[r],L)**n
    return ans
def projection(p):
    v,a,b,c,d,e=C.gens()
    # finite-regulator symmetry restored before reducing representatives
    r=(p+p.compose(v,c,d,a,b,e))/2
    r=(r+r.compose(v,b,a,d,c,e))/2
    print('change by exchange',len(r-p),flush=True)
    return {name:dump(transform(reduce_pair(r,4,i,j)*w,4)) for name,i,j,w in [('qq',0,1,1),('qg',0,2,4),('gg',2,3,1)]}
def generate(L,J):
    start=time.time()
    p=regulated(L,J)
    print('size',L,J,p.total_degree(),len(p),time.time()-start,flush=True)
    d=projection(p)
    print('projected',list(map(len,d.values())),time.time()-start,flush=True)
    mp.dps=78
    out={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        out[z]={k:mp.nstr(evaluate(read(v),z),30) for k,v in d.items()}
    print('half',out['0.5'],flush=True)
    (ROOT/('results/sbox3_%d%d.json'%(L,J))).write_text(json.dumps(dict(L=L,J=J,rows=d,point=out))+'\n')
if __name__=='__main__':generate(*map(int,sys.argv[1:]))
