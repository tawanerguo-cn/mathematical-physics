"""Check fixed-angle high poles, independent m=4..7 ray residues and LP change of variables."""
import json,gzip,hashlib,math,sys
from fractions import Fraction as F
from collections import defaultdict,Counter
import sympy as sy
from v20input import results
from v20rjoin import COLORS
from v20backrv_sum import bounds,filename,data
from v20rfguard import guard

def read(name):return json.loads((results/('v20'+name+'.json')).read_text(encoding='utf8'))
def exact(T):return {k:v for k,v in T.items()if v}
def compare_m(archive):
    branches=defaultdict(F)
    for i,row in archive['by_family']:
        for c,m,j,t in row:
            if m>=4:
                assert j==1
                branches[i,c,m]+=F(t)
    other=defaultdict(F)
    for i,c,n,t in read('backm4_sum')['by_family_xi_bm5']:
        if not n:other[i,c,4]-=3*F(t)
    for i,c,l,t in read('backm5_family'):
        if l==-5:other[i,c,5]-=4*F(t)
    for i,m,c,l,t in read('backm67_sum')['moments']:
        if l==-4:other[i,c,m]+=F(t)
    diff={k:(branches[k],other[k])for k in set(branches)|set(other)if branches[k]!=other[k]}
    assert not diff,(len(diff),list(diff.items())[:5])
    return dict(Counter(m for (i,c,m),t in branches.items()if t))
def counts(archive):
    totals=Counter();poles=Counter()
    for a,b in zip(bounds,bounds[1:]):
        src=json.loads(gzip.decompress(filename('int_%s_%s_5_5.json.gz'%(a,b)).read_bytes()))
        totals['retained']+=src['records'];totals['beta']+=src['records']-len(src['failed'])
        totals['extra']+=len(src['failed'])
        poles.update(dict(src['profile']))
        a0=data(a,b)
        assert not a0['failed']
        totals['nonnull']+=sum(any(pair) for i,r,cols,pair in a0['rows'])
    for k,h in archive['sha256'].items():assert hashlib.sha256((results/k).read_bytes()).hexdigest()==h
    return dict(totals),dict(poles)
def coeff(T,c,k):
    return sum((F(x)*F(m**(k-j),math.factorial(k-j))for a,m,j,x in T if a==c and j<=k),F(0))
def hard():
    a=read('hardpole_exact')['elementary']
    z,x=sy.symbols('z x')
    keys=sy.symbols('t q h g');L,M,D=sy.symbols('L M D')
    # Top powers of log(1-z) only. Li_2(z) and log z never supply log^2.
    out=[]
    for j in [0,1]:
        basis={}
        for tag,s in zip(('t','q','h','g'),keys):
            v=sy.sympify(a['basis'][tag],locals=dict(z=z,M=M,L=L,D=D))
            v=sy.expand(v).coeff(M,1+j).subs({D:0,L:0})
            v=sy.cancel((z**3*v).subs({z:1/(1+x)})*x)
            basis[str(s)]=[v.subs(x,0),sy.diff(v,x).subs(x,0)]
        out.append([[F(str(sy.sympify(r[j],locals={u:v[n]for u,v in basis.items()})))for r in a['cuts']['RV']]for n in (0,1)])
    return out
def hard_next():
    A=read('hardpole_exact')['elementary'];z,M=sy.symbols('z M')
    basis={key:sy.limit((1-z)*sy.sympify(v,locals={'z':z,'M':M,'L':0,'D':sy.pi**2/6}),z,1)
        for key,v in A['basis'].items()}
    return [[F(str(sy.expand(sy.sympify(r[k],locals=basis)).coeff(M,k)))for r in A['cuts']['RV']]for k in [0,1]]
def validate():
    a=read('backrv_join')
    assert a['complete']and a['projection1']==a['projection2']and not a['family_delta']
    q=a['projection1'];m=compare_m(a)
    total,poles=counts(a)
    lp=read('backrv_lead');assert lp['complete']and lp['log']==lp['other']
    h=hard();output={}
    P=read('backpole')['cuts']['RV']
    def hard_value(c,order,n,j):
        D=P.get(c,{}).get(str(order),{}).get(str(n),{}).get(str(j),{})
        assert not set(D)-{'0'},(c,order,n,j,D)
        return F(D.get('0','0'))
    nxt=read('backrv_next');assert nxt['complete']and nxt['log']==nxt['other']
    lower=read('backrv_lower');assert all(a['zero']for a in lower)
    hn=hard_next()
    for i,c in enumerate(COLORS):
        r=[coeff(q['log_raw'],c,k)for k in range(6)]
        s=[coeff(lp['log'],c,k)for k in range(6)]
        assert not r[0]and not s[0]
        ln=[coeff(nxt['log'],c,k)for k in range(5)]
        for j in range(2):assert ln[j]==hn[j][i],(c,j,ln,hn)
        for j in range(2):
            assert s[1+j]==h[j][0][i]and r[1+j]==h[j][1][i],(c,j,r,s,h)
        assert F(q['direct_b0'].get(c,'0'))==-120*r[5]
        assert F(q['lambda_b0'].get(c,'0'))==-120*r[5]+24*r[4]
        y=[u+2*v for u,v in zip(r,s)]
        for k in range(1,5):
            assert hard_value(c,k-5,-1,k)==s[k]
            assert hard_value(c,k-5,0,k)==y[k]
            assert hard_value(c,k-5,-1,k-1)==ln[k-1]
        output[c]=dict(xi_nlp=list(map(str,r)),xi_lp=list(map(str,s)),y_nlp=list(map(str,y)))
        output[c]['xi_lp_next']=[str(t)for t in ln]
        print(c,r[-1],s[-1],y[-1],ln[-1])
    obj=dict(scope='Born, bare RV, b=-epsilon. [b^(k-5) log^k] for k=0..5. xi=(1-z)/z LP,NLP on H=z^3 E. y=1-z NLP on E.',
             nonzero_family_color_entries_by_m=m,statistics=total,beta_terms_by_pole=poles,
             two_projection_changes=a['individual_changes'],fixed_angle_matches=42,full_pole_matches=84,values=output,
             next_scope='xi_lp_next uses b^(k-4) log^k for k=0..4 on H=z^3 E.')
    print(m,total,poles)
    filename('check.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj
if __name__=='__main__':guard(870);validate()
