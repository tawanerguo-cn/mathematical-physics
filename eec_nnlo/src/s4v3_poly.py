# SPDX-License-Identifier: GPL-3.0-or-later
"""Rational regulator coefficients for the different-current finite F. Q^2=1."""
from phase_mom3 import *
from poly_rr3 import gfun
from poly_v3 import kernel_poly
from collections import Counter
import time,sys
from s4v3_trace import factors,pctx,pairlist,sp
assert ctx(4)==pctx
one=pctx.constant(1)
def rows():
    v=json.loads((ROOT/'results/s4v3_scalar.json').read_text())
    for row in v['rows']:
        yield row['label'],pctx.from_dict({tuple(x[:6]):F(*x[6:]) for x in row['num']}),Counter(row['den'])

def kernel(J):
    val=factors.copy()
    val['s56']=one
    def log(a):return -sum((1-a)**n*F(1,n) for n in range(1,J+1))
    def moments(a,b,typ):
        # inverse of (1-t)b + t a with weights 1, t, -log(t)
        ret=0
        for n in range(J):
            for j in range(n+1):
                i=n-j
                c=F(1,n+1)
                if typ=='l1':c*=F(j+1,n+2)
                if typ=='Li':c*=sum(F(1,r) for r in range(j+1,n+2))
                ret+=c*(1-a)**j*(1-b)**i
        return ret
    def li(a,b):return (b-a)*moments(a,b,'Li')
    c,x,y,*_=kernel_poly(sp['12'],sp['34'],None,J)
    tri={'i3m':-c,'mX':x,'mY':y,'mZ':c-x-y}
    def get(label):
        f,args=label.split(':')
        if f in tri:return tri[f]
        a,b,*u=(val[k] for k in args.split(','))
        if f in ('l0','l1'):return -b*moments(a,b,f)
        m,n=u
        if f=='lsm1':
            return li(a,b)+li(m,n)+(log(a)-log(b))*(log(m)-log(n))-sum(F(1,j*j) for j in range(1,J+1))
        assert f in ('lsm1_2mh','lsm1_2mht')
        ans=-li(m,b)-li(n,b)-(log(a)-log(b))**2/2+(log(a)-log(m))*(log(a)-log(n))/2
        if f=='lsm1_2mh':ans=b*ans+((a-m-n)*b/2+m*n)*tri['i3m']
        return ans
    return get

def order(L,J,coverT=True):
    assert min(L,J)>=1
    block=list(rows())
    mx=Counter()
    for label,_,d in block:
        if label.startswith('lsm1_2mh:'):d[label.split(':')[1].split(',')[1]]+=1
        mx |= d
    mx.pop('s56')
    if not coverT:mx=Counter({k:n for k,n in mx.items() if not k.startswith('t')})
    get=kernel(J)
    v=one*0
    for label,p,d in block:
        v0=p*get(label)
        for k,n in (mx-d).items():v0*=factors[k]**n
        for k,n in (d-mx).items():
            if k!='s56':v0*=gfun(factors[k],J)**n
        v+=v0
    for k,n in mx.items():v*=gfun(factors[k],L)**n
    return v

def relabel(P,order):
    return P.compose(*(sp[order[int(i)-1]+order[int(j)-1]] for i,j in pairlist))
def project(P):
    # Local order 1,4,3,2 in project variables. Sum over the eight tree/loop orientations.
    # Same or cross pair in canonical variables. Recoil ordering is immaterial.
    orientations=('1432','2431','1342','2341','3214','3124','4213','4123')
    Q=sum(relabel(P,perm) for perm in orientations)/64
    print('sym',len(Q),Q.total_degree(),flush=True)
    out={}
    for key,i,j,w in [('same',0,1,2),('cross',0,2,4)]:
        print(key,flush=True)
        R=reduce_pair(Q,4,i,j)*w
        r=R(F(1,8),F(3,8),F(1,4),F(1,4))
        print("fixed angular",key,r,flush=True)
        out[key]=dump(transform(R,4))
        print('hypergeoms',len(out[key]),flush=True)
    return out

def main(L,J,coverT=True):
    start=time.time()
    P=order(L,J,coverT)
    print('ordered',len(P),P.total_degree(),round(time.time()-start,2),flush=True)
    coeff=project(P)
    print('project seconds',round(time.time()-start,2),flush=True)
    data=dict(L=L,J=J,coverT=coverT,coefficients=coeff,ordered_terms=len(P),degree=int(P.total_degree()),
              units='finite regulator, F=ref/16 only, kappa stripped, dz')
    mp.dps=64
    values=data['nine_z']={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        row={k:evaluate(read(v),z) for k,v in coeff.items()}
        values[z]={k:mp.nstr(v,35) for k,v in dict(**row,both=sum(row.values())).items()}
        print(z,values[z]['both'],flush=True)
    (ROOT/'results'/('s4v3_%d_%d%s.json'%(L,J,'_all' if coverT else ''))).write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]),'--partial' not in sys.argv)
