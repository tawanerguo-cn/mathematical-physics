"""Independent scalar and orbit checks, plus source and archive audits."""
import os
os.environ['V20JBEAM_PRECISION']='17'
import argparse,json
from mpmath import mp as m
from v20rfbeam_core import angular,gaussian,factor,t_moment,results,sources,display
from v20rfbeam_source import expanded
from v20rfbeam import s,load,save,powers

m.dps=65
B=m.mpf('0.0017')
h=1+B

def value(w):
    return m.fsum(m.mpf(int(v.p))/int(v.q)*B**j for j,v in enumerate(w.coeffs()))
def power(x,u):return m.fprod(v**j for v,j in zip(x,u,strict=True))
def gap(x,y):return abs(x-y)/(1+abs(y))
def scalar():
    err=[]
    for x,y in ((m.mpf('.19'),m.mpf('.43')),(m.mpf('.39'),m.mpf('.18'))):
        r=1-x-y;q=x+y;Lam=r*q
        mu=x*y/(r*q**2)
        N=m.gamma(h)*m.gamma(1-2*B)/B/m.gamma(1-B)
        def direct(a,k,rev):
            v=(x if rev else y)/q
            e=a+k-1-2*B
            return (m.gamma(h-a)*m.gamma(e)/m.gamma(k-B)/N
                   *Lam**(B-k)*mu**(-e)*m.hyp2f1(a,e,h,-v**2/mu))
        M=[Lam**B*mu**(2*B),y*(1-y)*direct(1,1,False),x*(1-x)*direct(1,1,True)]
        for rev in (False,True):
            for a in range(-4,5):
                for k in range(-4,5):
                    u=(0,-a,k)if rev else(-a,0,k)
                    test=m.fsum(M[i]*power((x,y,r,1-x,1-y,q),t)*value(w)
                                 for (i,t),w in angular(*u))
                    err.append(gap(test,direct(a,k,rev)))
    return err

def beta():
    err=[]
    for Y in map(m.mpf,('.235','.713')):
        for j in (0,1,2):
            z=(0,Y,1-Y)[j]
            H=(1-z)*m.hyp2f1(1,1+6*B,1+7*B,z)
            for ell in (range(1,5)if j else(0,)):
                for A,D in ((1,0),(3,2),(6,0),(8,3)):
                    v=m.beta(A+6*B,D+B)/m.beta(1+6*B,B)*m.hyp2f1(ell,A+6*B,A+D+7*B,z)
                    q=m.fsum(H**i*Y**p*(1-Y)**u*value(w)for i,p,u,w in t_moment(A,D,j,ell))
                    err.append(gap(q,v))
    return err

def radial():
    err=[]
    for k in (1,2):
        for tri in (False,True):
            for n in range(8):
                j=k-n+(1 if tri else -1)
                v=B*m.gamma(j-B)/m.gamma(1-B)*m.rf(h,n)/h
                err.append(gap(value(factor(k,n,tri)),v))
    return err

def orbit():
    # At b=0 a product of L distances has harmonics of order at most L.
    x,y=m.mpf('.25'),m.mpf('.19');r=1-x-y
    P=[0,1,m.mpc('.5','.9')]
    D,E=abs(P[2])**2,abs(P[2]-1)**2
    V=y+r*P[2];S=x*y+x*r*D+y*r*E
    err=[]
    for tri in (False,True):
        for c in map(m.mpf,('.31','.93')):
            center=1+c*(V-1)if tri else V
            for radius in map(m.mpf,('.35','.89')):
                for labels in ((),(0,1,2,2),(2,2,0,0,1),(0,0,0,2,1,1)):
                    v=m.fsum(m.fprod(abs(center+radius*m.expjpi(m.mpf(i)/16)-P[t])**2
                                 for t in labels) for i in range(32))/32
                    q=m.fsum((radius**2/(1 if tri else S))**n*c**l
                           *power((x,y,r,D,E,S),u)*int(w[0].p)/int(w[0].q)
                           for n,l,u,w in gaussian(labels,tri))
                    err.append(gap(q,v))
    return err

def check_integrals():
    out={}
    for fn in (scalar,beta,radial,orbit):
        u=fn()
        out[fn.__name__]=dict(n=len(u),max_scaled_error=m.nstr(max(u),8))
        print(fn.__name__,out[fn.__name__],flush=True)
        assert max(u)<m.mpf('1e-24')
    return dict(b=str(B),dps=m.dps,formal_precision=17,kernels=out)

def check_source(n):
    def table(gen):
        out={}
        for (_,I,J,p,c),L in gen:
            assert (I,J,p,c)not in out
            out[I,J,p,c]=sorted((a,tuple(x),tuple(d),u,v,r)for a,x,d,u,v,r in L)
        return out
    a=table(sources(n));b=table(expanded(n))
    assert a==b,[(key,len(a.get(key,[])),len(b.get(key,[])))for key in a.keys()|b.keys()if a.get(key)!=b.get(key)]
    return dict(groups=len(a),n=sum(map(len,a.values())))

def check_old():
    def old(name):return json.loads((results/(name+'.json')).read_text(encoding='utf8'))['rows']
    data=load('_0')['by_group']
    seen=set()
    for L in old('v20jbeam_colors')+old('v20jbeam_total'):
        c=L.get('col',4)
        key=display((L['id'],L['I'],L['J'],L['edges'],c))
        assert key not in seen
        seen.add(key)
        assert L['count']==data[key]['records']
        for j in powers:
            assert not s.expand(s.sympify(L['b'].get(str(j),'0'))-s.sympify(data[key]['b'][str(j)])),(key,j)
    assert seen==data.keys()
    return dict(groups=len(data),matched_orders=powers)

def check_tables():
    out={}
    for suffix in ('','_S','_J','_forest'):
        d=load(suffix)
        g=d['by_group']
        assert d['total_records']==sum(d['counts'].values())
        for c,row in d['b'].items():
            v=[t for t in g.values() if str(t['key'][-1])==c]
            assert sum(t.get('count',t.get('records'))for t in v)==d['counts'][c]
            for j,y in row.items():
                assert not s.expand(sum(s.sympify(w['b'][j]) for w in v)-s.sympify(y))
                assert not s.expand(16*s.sympify(d['spectrum_b'][c][j])-s.sympify(y))
        out['base'+suffix]=dict(n=d['total_records'],groups=len(g))
    assert sum(load('_direct')['counts'].values())==222
    out['direct']={'n':222}
    z=load('_test')
    original=load('')
    for k,row in z['by_group'].items():
        for j,v in row['b'].items():
            assert not s.expand(s.sympify(v)-s.sympify(original['by_group'][k]['b'][j]))
    out['inserted_angular_denominator']=list(z['by_group'])
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    a=ap.parse_args()
    rec=check_integrals()
    rec['source']={n:check_source(n)for n in (0,1)}
    save('_kernels',rec)
    if a.full:
        rec['leading_angle']=check_old()
        rec['totals']=check_tables()
        save('_checks',rec)
    print(rec,flush=True)

