"""Independent monomial, sum and recoil checks of the corrected hard mask projection."""
from v20jpent_cross import records,equivalences,saved,tag
from v20jpent_full import fullterms
from v20jric_extra import charts
from v20input import results
from flint import fmpq as Q
import sympy as s
from math import prod
from collections import defaultdict
import json
def evaluated(A,v):return A.u(v)/A.v(v)
def check(c,E,T,U,W,Z,vb):
    A=1-T*U
    X=T*(1-U)/A
    Y=(1-T)*(1-W)/A
    R=(1-T)*W/A
    P=T*Z;Q0=T*(1-Z);F=1-T
    om=A/(1-T)
    direct=defaultdict(Q);cached=defaultdict(Q)
    count=0
    for dt0 in range(3):
        for pw,nu,eta,A0,coef in fullterms(c,E,2,dt0):
            p,q,f,x,y,r,v,w,d,g=pw
            for j,dt,term,g0 in charts((f,q,p,r,y,x,d,w,v,g),2-dt0):
                vals=(F,Q0,P,R,Y,X,1-R,1-X)
                obs=prod(k**int(h)for k,h in zip(vals,term[:8]))
                obs*=prod(z for i,z in enumerate((X,Y,R))if j!=i)
                obs*=T**(1+dt)*(1-T)/A**2
                obs/=((T*(1-T)/A)**2*U*(1-U)*W*(1-W))**g
                direct[j,tuple(nu),eta,A0,g]+=evaluated(coef,vb)*g0*obs
                count+=1
    for (j,pw,r,y,d,p,q,g,nu,eta,A0),v in records(c,E).items():
        basis=(T,1-T,U,1-U,A,W,1-W,om-W,Z,1-Z)
        indices=pw+(r-g,y-g,d,p,q)
        cached[j,tuple(nu),eta,A0,g]+=evaluated(v,vb)*prod(z**int(h)for z,h in zip(basis,indices))
    for k in set(direct)|set(cached):
        assert direct[k]==cached[k],(c,E,k,direct[k]-cached[k])
    return count
def read(name):return json.loads((results/(name+'.json')).read_text(encoding='utf8'))
def run():
    backup=read('v20jpent_pre11')
    corrected=read('v20jpent_all48')
    summ=defaultdict(lambda:defaultdict(lambda:s.S.Zero))
    checks=defaultdict(int);rows=[]
    for (c,E),same in equivalences().items():
        if not set(E)&{11,13}:continue
        for vals in ((Q(3,7),Q(4,9),Q(2,5),Q(5,11),Q(2,13)),(Q(7,9),Q(1,4),Q(5,7),Q(3,8),Q(-1,7))):
            checks['monomials']+=check(c,E,*vals)
        for C,f in same:
            name=tag(C,E)
            old=backup[name+'_cut2all']
            new=read(name+'_cut2fixed')
            delta={k:s.expand(s.sympify(new[k])-s.sympify(old[k]))for k in new}
            for k,w in delta.items():summ[C][k]+=w
            rows.append([C,E,delta])
    for c in summ:
        for k,w in summ[c].items():
            assert not s.expand(s.sympify(corrected['A3_RV_b'][c][k])-s.sympify(backup['v20jpent_all48']['A3_RV_b'][c][k])-w)
    for key,R in read('v20jpent_auditfix').items():
        fixed=read('v20jpent_FFF_'+key+'_cut2fixed')
        table=read('v20jreik_i2')[key]['FFF']
        for j,values in R['fixed']['0'].items():
            for k,z in values.items():
                assert not s.expand(s.sympify(z)-s.sympify(table[j][k]))
                checks['independent_non_gram']+=1
        for j,values in R['direct_minus_fixed_gram'].items():
            for k,z in values.items():
                assert not s.sympify(z)
                checks['independent_gram']+=1
        for k,z in fixed.items():
            assert not s.expand(s.sympify(z)-sum(s.sympify(t[k])for t in R['totals'].values()))
    assert summ['FFF']['-4']==s.Rational(11,160)
    data=dict(checks=dict(checks),changed=rows,difference_A3_RV_b=summ)
    (results/'v20jpent_delta11.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
    print(dict(checks),len(rows),[(c,summ[c]['-4'],summ[c]['-3'])for c in summ])
if __name__=='__main__':run()

