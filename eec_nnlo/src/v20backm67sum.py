"""Restore the angular factor and all Γ(1+s b) factors for the bare RV NLP branches."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backm67exact import *
from v20backm67lead import read_part
from hashlib import sha256
R=sy.Rational
def sig(t,w,X,s,Y):
    rates=gamma_groups(w,X,s)
    T=Counter()
    for v,u in zip(rates,s):T[v]+=u
    return tuple(sorted((c,j)for c,j in T.items()if c and j))
@lru_cache(None)
def restore(m,n,signature,level):
    # This is b times the complete prefactor. Negative n contributes the ordinary
    # z^(-3-n-m b) Taylor coefficient through order -n in y=1-z.
    assert n<=0 and level>=0
    b=Series([0,1],prec=level+1)
    P=(2+4*b)/((1-m)*(1+(5-m)*b)*(2+(5-m)*b))
    for j in range(-n):
        P*=((1-m)*b+j)/(3+(5-m)*b+j)*(3+n+m*b+j)/(j+1)
    a=[sy.S.One]
    def factor(h):
        sk=2**h+(1-m)**h-1-(5-m)**h+sum(q*v**h for v,q in signature)
        if h%2==0:sk+=2*(1-2**h)
        return (-1)**h*sk*sy.zeta(h)
    for j in range(1,level+1):
        a.append(sy.expand(sum((factor(h)*a[j-h]for h in range(2,j+1)),sy.S.Zero)/j))
    return [sy.expand(sum(R(str(P[j-h]))*a[h]for h in range(j+1)))for j in range(level+1)]
def add_totals(rows,tables):
    sums=defaultdict(lambda:sy.S.Zero);byray=[];ct=Counter();seen=Counter();raw=Counter()
    for i,j,m,l,Z,O in rows:
        h=sig(*tables[i,j]);seen[m,h]+=1
        T=defaultdict(lambda:sy.S.Zero)
        for n,c,p,q in Z:
            raw[m,n,p]+=1
            assert p<=1
            v=sy.sympify(q)
            for k,f in enumerate(restore(m,n,h,1-p)):
                T[c,p+k-1]+=v*f
        a=[]
        for (c,p),w in sorted(T.items()):
            u=sy.expand(w)
            if u:
                sums[m,c,p]+=u;a.append([c,p,str(u)]);ct[m,p]+=1
        byray.append([i,j,m,a])
    return byray,{k:sy.expand(v)for k,v in sums.items()if sy.expand(v)},ct,seen,raw
def run():
    name='periods_0_1016'
    doc=read_part(name)
    assert doc['complete']and len(doc['rows'])==295
    L=read_part('sum');byray,totals,ct,signatures,raw=add_totals(doc['rows'],sets())
    for (i,j,m,A),(u,v,w,B)in zip(byray,L['by_ray'],strict=True):
        assert (i,j,m)==(u,v,w)
        first={(c,p):z for c,p,z in A if p<=-4}
        ref={(c,p):z for c,r,t in B for p,z in zip((-5,-4),(r,t))if z!='0'}
        assert first==ref,(i,j,m,first,ref)
    assert all(-5<=p<=0 for _,_,p in totals)
    p=results/('v20backm67_'+name+'.json')
    out=dict(cut='RV',scope='Born dz, coefficient of y^(m b) y^0 only. All Gamma, cosine and Beta factors restored.',
             source=p.name,sha256=sha256(p.read_bytes()).hexdigest(),
             gamma_classes=[[m,S,x]for (m,S),x in sorted(signatures.items())],source_poles=[[m,n,p,x]for (m,n,p),x in sorted(raw.items())],
             by_ray_fields=['family','ray','m','data [[color index,b power,value]]'],by_ray=byray,
             by_ray_nonzero=[[m,p,x]for (m,p),x in sorted(ct.items())],
             totals=[[m,colors[c],p,str(totals.get((m,c,p),0))]for m in (6,7)for c in range(len(colors))for p in range(-5,1)])
    save('_all',out)
    print('nonzero',totals,'counts',ct,'classes',signatures,flush=True)
if __name__=='__main__':run()
