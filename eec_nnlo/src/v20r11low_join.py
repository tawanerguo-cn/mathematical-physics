"""Check all coverage keys, compare the unshifted branch with the LP tables."""
from v20r11low_sum import *
def dec(a):return {int(k):sym(v)for k,v in a.items()if int(k)<=0}
def eq(a,b):return all(not s.expand(a.get(k,0)-b.get(k,0))for k in a.keys()|b.keys())
def addto(a,b):
    for k,v in b.items():a[k]=a.get(k,0)+v
def join(lp):
    tag='lp'if lp else 'nl'
    groups=defaultdict(dict);S=defaultdict(dict)
    expected={(c,N,j,t) for N in chains for c in colors(N,lp)for j in range(3)
              for t in ([0]if 7 in N else [t for t in N if t>7]or[11])}
    data={}
    bub=[(c,N,j)for c,N,j,t in sorted(expected)if not t]
    if all(path(N,j,c,lp).exists()for c,N,j in bub):
        save(tag+'_bub',[[c,N,j,load(path(N,j,c,lp))]for c,N,j in bub])
    for c,N,j,z in tab(tag+'_bub'):
        key=c,tuple(N),j,0
        assert key not in data
        data[key]=dec(z)
    for j in range(3):
        for t in (11,15):
            for c,N,z in tab('%s_%d_%d'%(tag,j,t)):
                key=c,tuple(N),j,t
                assert key not in data
                data[key]=dec(z)
    assert set(data)==expected,set(data)^expected
    for (c,N,j,t),z in data.items():
        addto(groups[c,N],z)
        addto(S[c],z)
    by_N=[[c,N,encode(a)] for (c,N),a in sorted(groups.items())]
    terms=[[c,0,0,int(k),v]for c in sorted(S)for k,v in encode(S[c]).items()]
    check=[]
    if lp:
        for j in range(3):
            for t in (11,15):
                for c,N,z in load(res/('v20jreik_%d_%d.json'%(j,t))):
                    key=c,tuple(N),j,t
                    assert eq(data[key],dec(z)),key
                    check.append([c,N,j,t])
        for k,w in load(res/'v20jrplain.json')['parts'].items():
            c,u=k.split('_')
            N=next(n for n in chains if name(n)==u)
            assert eq(groups[c,N],dec(w['A'])),(k,encode(groups[c,N]),w['A'])
            check.append([c,N])
        # The full Fff leading-power coefficient is an independent Barnes integral.
        e=s.Symbol('e')
        K=s.sympify(load(res/'v20end_barnes.json')['3']['K'],locals={'e':e})
        z={k:K.coeff(e,k)*s.Rational(-1 if k%2 else 1,16)for k in range(-6,1)}
        assert eq(S['Fff'],z),(encode(S['Fff']),encode(z))
        check.append(['Fff',[0,3],'Barnes'])
    out=dict(normalization='bare RV a^3 / Born, b=-epsilon, z^(-1+3b)'if lp else 'bare RV a^3 / Born, b=-epsilon, z^(3b)',
             prefixes=[[0,3],[0,1,3],[0,7]],chains=chains,rows=len(data),by_N=by_N,terms=terms)
    if lp:out['LP_checks']=check
    save('lp_sum'if lp else 'sum',out)
    print(tag,'terms',len(terms),'groups',len(by_N),'checks',len(check))
    for c,p,q,n,v in terms:print(c,n,v)
if __name__=='__main__':join('--lp'in sys.argv)
