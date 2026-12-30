"""Exact W(b) P^{-1} b² endpoint through b^3 for all six inserted-edge channels."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from v20backuv_wsource import *
from v20backuv_int import sector,reduce,diag_odd,plus
from v20backuv import BASIS,FULL_BASIS
CACHE=ROOT/'results/v20backuv_w.json'
def cache(nmax):return CACHE if not nmax else CACHE.with_name(f'v20backuv_w{nmax}.json')
def raw(c,j,bmax,nmax,stored):
    # Keep direct and exchanged detector rows separately through the final contraction.
    x=defaultdict(lambda:defaultdict(P))
    for rev in (False,True):
        data=read(c,rev,j,bmax,nmax)if stored else store(c,rev,j,bmax,nmax,True)
        for n,row in data.items():
            if n<{'B':-1,'H':0,'L':-2}[c]:assert not row,(c,j,rev,n)
            for k,q in row.items():
                assert k[-1]<=2,(c,j,rev,k)
                x[n][k]+=q
    return {n:{k:q for k,q in row.items()if q}for n,row in x.items()}
def channel(j,bmax=3,nmax=0,stored=False):
    W={c:raw(c,j,bmax,nmax,stored)for c in 'BLH'}
    out=defaultdict(Q)
    odd={};poles={}
    for n in range(-1,nmax+1):
        t=2*n+1
        if t<=2*nmax:
            odd[t]=diag_odd(t,denom('L',t),W['L'].get(t,{}))
        obj=defaultdict(dict)
        for c in 'BLH':
            m=2*n if c=='L'else n
            v=sector(c,m,W[c].get(m,{}),denom(c,m))
            for k,y in v.items():plus(obj[k],y,1)
        poles[n]=sum(bool(g and key[-1])for key,g in obj.items())
        for (col,b,k,pole),g in obj.items():
            if not g:continue
            y=reduce(g)
            assert not pole or not y,(j,n,col,b,k,pole,y)
            for h,q in y.items():
                ix=BASIS.index(FULL_BASIS[h])
                out[b,COLORS[col],n,k,ix]+=Q(str(q))
    return {k:v for k,v in out.items()if v},odd,poles
def serialize(x):return [[*k,str(q)]for k,q in sorted(x.items())if q]
def save(bmax=3,nmax=0,stored=False,path=None):
    if path is None:path=cache(nmax)
    t=defaultdict(Q)
    data=dict(scope='b^2 W/P. y=1-z. b=-epsilon. Eq. (13) of v20fourw.md. No outer phase factor or g1.',
        colors=COLORS,basis=BASIS,nmax=nmax,bmax=bmax,sources=inputs(),marks={})
    for j in J:
        a,u,p=channel(j,bmax,nmax,stored)
        data['marks'][str(j)]=dict(odd_zero_periods=u,pole_words_before_reduction=p,rows=serialize(a))
        for k,v in a.items():t[k]+=v
        print('mark',j,len(a),u,p,usage(),flush=True)
    data['rows']=serialize(t)
    print('sum',len(data['rows']),sorted({k[-1]for k,v in t.items()if v}),flush=True)
    path.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return t
def table(path=CACHE):
    rec=json.loads(path.read_text(encoding='utf8'))
    assert rec['sources']==inputs()and tuple(rec['basis'])==BASIS
    return {(b,col,n,k,h):Q(q)for b,col,n,k,h,q in rec['rows']}
def evaluate(z,nmax=0,digits=50,*,path=None,phase=True):
    """Rows are six colors. Columns are b^-2..1 in W or b^0..3 in b² W/P."""
    from v20backuv import constants,mp,np
    if not isinstance(nmax,int)or nmax< -1:raise ValueError('invalid truncation order')
    if path is None:path=CACHE if nmax<=0 else cache(max(6,nmax))
    t=table(path)
    if nmax>max(k[2]for k in t):raise ValueError('coefficient unavailable')
    with mp.workdps(digits+18):
        y=1-mp.mpf(str(z))
        if not 0<y<1:raise ValueError('open angle required')
        l=mp.log(y)
        v=constants()
        u=np.full((6,4),mp.zero,dtype=object)
        for (b,c,n,k,h),q in t.items():
            if n<=nmax:u[COLORS.index(c),b]+=y**n*l**k*v[h]*int(q.p)/int(q.q)
        if phase:
            r=(1,-3,7-2*v[1],-15+6*v[1]+8*v[2]/3)
            for b in range(3,0,-1):
                for s in range(1,b+1):u[:,b]+=r[s]*u[:,b-s]
        return u
if __name__=='__main__':
    n=next((int(t)for t in sys.argv[1:]if t.isdecimal()),0)
    save(nmax=n,stored='--stored'in sys.argv)
