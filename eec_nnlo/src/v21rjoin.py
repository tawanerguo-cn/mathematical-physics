"""Physical z^1 row. Infer missing poles only where forced; never fit a finite part.

The public result requires all six input branches and all Laurent checks. The
progress mode can also report provable logs before the last branch finishes.
"""
from v20rjoin import COLORS,weights,res,zero,source,fac,exact,dp,serial,row_sum,hashlib,sp,json
from v20rfringjob import write
from collections import defaultdict
from functools import lru_cache


def clean(x):
    x=exact(x)
    if x.free_symbols or x.has(sp.nan,sp.zoo,sp.oo):raise ValueError(x)
    return x


class Rows:
    def __init__(self):
        self.hashes={}
        self.parts={}
        self.missing={}
        self.log2={}
        self.overlaps=0
        self.detail={}

    def get(self,id):
        f=res/(id+'.json')
        h=f.read_bytes()
        self.hashes[f.name]=hashlib.sha256(h).hexdigest()
        return json.loads(h)

    def exists(self,id):return (res/(id+'.json')).is_file()

    def put(self,cut,m,c,a):
        assert c in COLORS
        row={int(i):clean(x)for i,x in a.items()}
        assert all(-7<=k<=0 or not v for k,v in row.items())
        r=row_sum(row)
        if (cut,m,c)in self.parts:
            assert self.parts[cut,m,c]==r
            self.overlaps+=1
        self.parts[cut,m,c]=r

    def terms(self,d):
        P=defaultdict(dict)
        for c,n,l,k,v in d['terms']:
            assert n==1 and l==0 and c in COLORS and -7<=k<=0 and k not in P[c]
            P[c][k]=clean(v)
        return P

    def load(self,partial=False):
        rr=self.get('v21rr2')
        assert rr['complete'] and not rr['missing'] and rr['m']==2
        a=self.get('v21r10_m2')
        assert a['lanes']=={'01':240,'10':425}and a['highest_b']==0
        RV=self.terms(a)
        prev=self.get('v20rlog_n1')
        assert prev['complete']
        self.log2=prev['coefficients']
        for c in COLORS:
            self.put('RR',2,c,rr['powers']['4'][c]['Z'])
            self.put('RV',2,c,RV[c])
            for j,x in self.log2[c]['middle'].items():
                assert sp.expand(self.parts['RV',2,c][int(j)]+self.parts['RR',2,c][int(j)]-clean(x))==0
        for m in (1,2,3):self.put('RR',m,'Fff',{})
        self.ff=self.get('v20ffcol')['coefficients']['1']
        if self.exists('v21rhard_C1'):
            x=self.get('v21rhard_C1')
            assert x['groups']==630 and x['top']==0 and x['coherent_check']
            for c in COLORS:self.put('RR',1,c,x['RR_C1'][c])
        elif partial and self.exists('v21rhard_colors'):
            x=self.get('v21rhard_colors')
            assert x['complete_colors']==[COLORS[i]for i in x['complete_color_indices']]
            for c in x['complete_colors']:self.put('RR',1,c,x['RR_C1'][c])
        else:assert partial
        if self.exists('v21rfjoin'):
            x=self.get('v21rfjoin')
            assert x['complete']and x['records']==11694826 and not x['missing']and x['N']==2
            for c in COLORS:self.put('RR',3,c,x['spectrum_b'][c])
        elif partial:
            if self.exists('v21rfjoin_partial'):
                x=self.get('v21rfjoin_partial')
                for c,a in x['spectrum_b'].items():self.put('RR',3,c,a)
        else:raise ValueError('v21rfjoin missing')
        if self.exists('v21r00_sum')or partial:
            x=self.get('v21r00_sum'if self.exists('v21r00_sum')else'v21r00_partial')
            assert x['total_rays']==965 and x['through_b']==0 and (partial or x['complete'])
            t=self.terms(x)
            for c in x['complete_colors']:self.put('RV',1,c,t[c])
        if self.exists('v21r11_sum'):
            x=self.get('v21r11_sum')
            assert x['complete']and len(x['chains'])==16 and len(x['sources'])==5
            t=self.terms(x)
            for c in COLORS:self.put('RV',3,c,t[c])
        elif not partial:raise ValueError('v21r11_sum missing')
        else:
            # Accept a color provisionally only when all its ordinary pentagons,
            # the extra numerator, and all the other topologies are available.
            G=self.get('v21r11pen_input')['groups']
            tags=['v21r11'+n+'_sum'for n in ['low','tri','box','7']]
            R=[self.terms(self.get(n))for n in tags]
            for c in COLORS:
                cols=[a[c]for a in R]
                for g in G:
                    if c in g['counts']:
                        f='v21r11pen_%02d'%g['id']
                        if not self.exists(f):break
                        u=self.get(f)
                        assert u['id']==g['id']
                        if c not in u['b']:break
                        cols.append(dp(u['b'][c]))
                else:
                    self.put('RV',3,c,row_sum(*cols))
        return self

    def cell(self,c):
        T=source(1)
        def v(k,l):return T.get((c,k,l),zero)
        a={}
        missing=[]
        placeholders=set()
        for m in (1,2,3):
            for cut in ('RR','RV'):
                if (cut,m,c)in self.parts:a[cut,m]=self.parts[cut,m,c]
                else:
                    missing.append(cut+str(m))
                    a[cut,m]={p:sp.Symbol('%s%d_%s_%d'%(cut,m,c,-p))for p in range(-7,1)}
                    placeholders.update(a[cut,m].values())
        def fixed(x):return not(x.free_symbols&placeholders)
        B={m:row_sum(a['RR',m],a['RV',m])for m in (1,2,3)}
        def line(k,l):
            return sp.expand(v(k,l)+sum(B[m][k-l]*m**l for m in (1,2,3))/fac(l))
        # b^p, p<=-2: the constant and first logarithm determine the two
        # outer slopes. Substitute only missing terms, never overwrite input.
        forecast={}
        for p in range(-7,-1):
            r=-v(p,0)-B[2][p]
            b3=sp.expand((-v(p+1,1)-2*B[2][p]-r)/2)
            b1=sp.expand(r-b3)
            forecast[str(p)]=list(map(str,(b1,b3)))
            for m,y in ((1,b1),(3,b3)):
                if fixed(B[m][p]):assert B[m][p]==y,(c,m,p,B[m][p]-y)
                else:B[m][p]=y
        # b^-1 has one remaining equation. A single complete slope suffices.
        choices=[]
        if fixed(B[1][-1]):choices.append(sp.expand(v(0,1)-3*v(-1,0)-B[2][-1]-2*B[1][-1]))
        if fixed(B[3][-1]):choices.append(sp.expand(v(0,1)-v(-1,0)+B[2][-1]+2*B[3][-1]))
        if len(choices)==1:
            m=1 if fixed(B[3][-1])else 3
            B[m][-1]=sp.expand(-v(-1,0)-B[2][-1]-B[4-m][-1])
        residual={}
        for k in range(-7,1):
            for l in range(8+k):
                if k==0 and l<=2:continue
                z=line(k,l)
                if fixed(z):assert not z,(c,k,l,z)
                elif z:residual[str((k,l))]=str(z)
        logs=[line(0,j)for j in range(3)]
        assert logs[2]==clean(self.log2[c]['log2'])
        assert all(y==logs[1]for y in choices)
        assert fixed(logs[1])==bool(choices)
        if c=='Fff':
            assert all(x==clean(y)for x,y in zip(logs,self.ff,strict=True)),logs
        return dict(missing=missing,RR=[serial(a['RR',m])for m in (1,2,3)],RV=[serial(a['RV',m])for m in (1,2,3)],
                    middle=serial(B[2]),required_outer_poles=forecast,unverified_equations=residual,
                    single_log_routes=len(choices),log=[str(x)if fixed(x)else None for x in logs],
                    numeric=[str(sp.N(x,36))if fixed(x)else None for x in logs],
                    affine=[str(x)for x in logs])


def evaluate(partial=False):
    s=Rows().load(partial)
    d={c:s.cell(c)for c in COLORS}
    complete=all(not a['missing']and not a['unverified_equations'] and a['single_log_routes']==2 for a in d.values())
    if not partial:assert complete
    V=[sp.expand(sum(u*exact(d[c]['affine'][i])for c,u in zip(COLORS,weights)))for i in range(3)]
    assert V[2]==clean(s.log2['nf5']['log2'])
    d['nf5']=dict(log=[str(x)if not x.free_symbols else None for x in V],affine=list(map(str,V)),
                  numeric=[str(sp.N(x,38))if not x.free_symbols else None for x in V])
    return dict(n=1,N=2,scope='Born dz, a^3, mu=Q, z^1. b=-epsilon. log=[1,log z,log^2 z]. '
                'Missing bare slots are formal variables. The required outer poles follow from cancellation, '
                'and are checked against every available completed outer slope. No finite part is inferred.',
                complete=complete,colors=list(COLORS),weights=list(map(str,weights)),sha256=s.hashes,
                coefficients=d)


if __name__=='__main__':
    import sys
    from v20rfseven_guard import install
    install(520)
    partial='--progress'in sys.argv
    x=evaluate(partial)
    for c,t in x['coefficients'].items():print(c,t.get('missing',[]),t['numeric'])
    write(res/('v21rjoin_partial.json'if partial else'v21rjoin.json'),x)
