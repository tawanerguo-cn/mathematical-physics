"""Fff from the full-angle vacuum-polarization solution. No v20rlog input
enters the expansion. The comparison uses it only after forming the result.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
from flint import ctx
import nf2_limits as old
from nlo_ss import TABLE
from v20rlog import evaluate,source,middle

ROOT=Path(__file__).resolve().parents[1]
res=ROOT/'results'
L,z=old.L,old.z
d=s.Rational(2,3)
Z=s.zeta(2)

def read(name):
    return json.loads((res/(name+'.json')).read_text(encoding='utf8'))

def old_solution():
    parts=dict(PP=old.primary(),PS=old.mixed(),SS=old.secondary())
    parts['sum']=[s.expand(sum(t))for t in zip(*parts.values())]
    known=read('nf2_limits')
    for k,T in parts.items():
        for label,v in zip(('z0_LP','z0_NLP','z1_LP'),T):
            assert not s.expand(v-s.sympify(known[k][label]))
    return parts

def mixed_top():
    """Record the coefficient of each GPL and zeta monomial BEFORE expanding.
    U_1 multiplies d and U_2 multiplies 2*d**2.
    """
    def rat(poly):
        assert all(not k%2 for k,n,q in poly)
        return sum(s.Rational(n,q)*(1-1/z)**(k//2)for k,n,q in poly)
    R=[]
    for i,row in enumerate(read('ps_hpl')):
        U=defaultdict(int)
        for w,j,k,t,(a,b)in row:
            assert j<=i and (not w or w[-1])
            if j==i:U[tuple(w),k,t]+=s.cancel(rat(a)/rat(b))
        R.append(U)
    assert set(R[1])==set(R[2])
    for key,coeff in R[1].items():assert not s.cancel(R[2][key]-coeff/2)
    Q=R[1]
    assert set(Q)=={((),0,0),((),1,0),*((w,0,0)for w in ((1,),(-1,),(0,1),(0,-1)))}
    assert Q[(1,),0,0]==Q[(-1,),0,0]and Q[(0,1),0,0]==Q[(0,-1),0,0]
    # G(1)+G(-1)=-log(1-z), G(0,1)+G(0,-1)=(Li2(z)+log^2(1-z)/2)/2.
    return {'1':d*Q[(),0,0],'Z':d*Q[(),1,0],'log':d*Q[(1,),0,0],
            'dilog':d*Q[(0,1),0,0]/2}

def secondary_top():
    def rational(row):
        p,q,n=row
        return s.Poly(p,z).as_expr()/(q*z**n)
    a,b=([rational(p)for p in TABLE[tag][i][:3]]for tag,i in [('B',1),('C',2)])
    assert all(not s.cancel(u+2*d*v)for u,v in zip(b,a))
    return dict(zip(('1','atanh','half_log'),(-v for v in a)))

def primary_top():
    table=read('ibp_pp')
    # Li3(1-z) has at most one L; all other non-logarithmic symbols are regular.
    for tag,D in (('B_pp',0),('C_pp',1)):
        for k in table[tag]:
            p=s.sympify(k,locals={'lz':L,'L3t':L})
            assert s.degree(p,L)<=D

def basis(label,n):
    if n<0:return 0
    if label=='1':return int(n==0)
    if label=='Z':return Z if not n else 0
    if label=='log':return s.Rational(1,n)if n else 0
    if label=='dilog':return s.harmonic(n)/n if n else 0
    if label=='atanh':return s.Rational(1,2*n+1)
    if label=='half_log':return s.Rational(1,2*n+2)
    raise KeyError(label)

def coefficients(block,N):
    # Divide each rational prefactor as a Laurent series times its regular basis.
    out=defaultdict(int)
    for label,P in block.items():
        A,B=[s.Poly(p,z).as_dict()for p in s.fraction(s.cancel(P))]
        q=min(B)[0]
        v=defaultdict(int)
        for i in range(-q,N+1):
            num=sum(a*basis(label,i+q-j)for (j,),a in A.items())
            corr=sum(a*v[i+q-j] for (j,),a in B.items()if j>q)
            v[i]=s.expand((num-corr)/B[(q,)])
            out[i]+=v[i]
    assert all(not s.expand(v)for i,v in out.items()if i< -1)
    return {i:s.expand(out[i])for i in range(-1,N+1)}

def predict(n):
    """C_F f^2: exact log^2 coefficient and three implied double poles at any n."""
    if not isinstance(n,int) or n< -1:raise ValueError(n)
    A=-s.Rational(3,2)-sum(x*s.harmonic(n+5-i)for i,x in enumerate((9,-24,18,-4)))
    a=(-264,456,-217,-5,-595,8325,-30260,40500,-18000)
    t=(-88,108,-33,0,0,-460,3920,-9000,6000)
    g=(-8,128,-528,800,-400)
    P=-s.Rational(sum(a[:n+5]),45)
    P+=sum(s.Rational(k,15)*basis('log',n+5-i)for i,k in enumerate(t))
    P+=sum(k*(basis('dilog',n-i)+basis('Z',n-i))for i,k in enumerate(g))
    Q=(s.Rational(3,2*n+5)-s.Rational(1,2*n+7))/12
    Q-=(s.Rational(6,n+3)-s.Rational(6,n+4)+s.Rational(11,n+5))/30
    C=s.expand(d*(P+2*Q))
    return A,P,Q,C,(s.expand(d**2*A-d*P),-2*d*Q,C)

def run(N=32):
    ctx.threads=1
    t=old_solution()
    primary_top()
    p=mixed_top();q=secondary_top()
    P=coefficients(p,N);Q=coefficients(q,N)
    rows=[]
    for i in range(-1,N+1):
        x=s.expand(d*(P[i]+2*Q[i]))
        R=source(i)
        hard=s.expand(R['Fff',0,2]-2*R['Fff',-1,1]+s.Rational(3,2)*R['Fff',-2,0])
        implied=s.expand(-2*d*Q[i])
        A,ps,ss,cf,poles=predict(i)
        assert not any(s.expand(v)for v in (ps-P[i],ss-Q[i],cf-x,implied-poles[1]))
        assert not s.expand(R['Fff',-2,0]+d**2*A)
        assert not s.expand(R['Fff',-1,1]+sum(j*v for j,v in enumerate(poles,1)))
        assert not s.expand(hard-d*(P[i]+Q[i])),(i,hard,P[i],Q[i])
        assert not s.expand(x-hard+implied/2)
        if i in (-1,0):
            predicted=read('v20rlog')['coefficients'][str(i)]['Fff']['required_b']['-2']
            assert all(not s.expand(u-s.sympify(v))for u,v in zip(poles,predicted))
            assert x==evaluate(i,'Fff')==t['sum'][i+1].coeff(L,2)
            assert implied==middle(i)['Fff',-2]
            assert x==s.sympify(read('v20rlog')['coefficients'][str(i)]['Fff']['log2'])
        rows.append(dict(n=i,log2=x,implied_poles_123=poles,source_projection=hard,implied_middle_pole=implied,
                         direct_middle_checked=i<=0))
    record=dict(scope='Born, mu=Q, a^3 C_F (T_F n_f)^2, open dz. L=log z.',
        coefficients={str(i):{'log'+str(j):t['sum'][i+1].coeff(L,j)for j in range(3)}
                      for i in (-1,0)},
        independent_channels={k:dict(zm1=v[0],z0=v[1],back=v[2]) for k,v in t.items()},
        all_powers_identity='C_log2 = (2/3)(B_PS_log1 + 2 B_SS_log1). Verified in the unexpanded rational and GPL tables.',
        B_PS_log1=p,B_SS_log1=q,
        basis={'1':'1','Z':'pi^2/6','log':'-log(1-z)','dilog':'Li2(z)+log(1-z)^2/2',
               'atanh':'atanh(sqrt(z))/sqrt(z)','half_log':'-log(1-z)/(2*z)'},
        comparison='Direct v20rlog double logs and middle b^-2 poles for n=-1,0. For n>0, only VV+UV is checked independently; implied_middle_pole is a prediction from the full-angle result.',
        rows=rows)
    (res/'v20nineflseries.json').write_text(json.dumps(record,default=str,indent=1)+'\n',encoding='utf8')
    print(record['coefficients'],flush=True)
    print('all-power identities, checked projections',len(rows),'through',N,flush=True)
    return record

if __name__=='__main__':run()
