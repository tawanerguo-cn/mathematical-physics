"""Angular rule diagnostics from known three-body and pole moments."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20cmna import *
from v20na_residue import summary

def generate():
    r=read('v20na_residue')
    table={}
    for z,w in terms(enriched()).items():
        k=str(z)
        if k in r:
            p=r[k]
            if p.get('H3') is None:p=na.getrow(z)
        else:
            p=summary(k,False)
            import v20hard
            p['H3']=float(v20hard.evaluate(k,8)[4])
        tau=read('v20natri')['decimal']
        T=.5*sum(float(tau[str(j)])*p['hard_tree'][1-j]for j in (-1,0,1))
        d=p['D']
        q=p['nu_poles_R_minus_S_minus_D']
        table[z]=[p['H3'],d[-1],p['P_minus_A']+T-d[-1],*[a+b for a,b in zip(d,q)]]
        print('z',z,'check',np.array(table[z])*w,flush=True)
    r=read('v20cmna_dalitz')['decimal']
    ref=[float(read('v20hard_c')['decimal']['FAf']),r['D0'],r['shift'],*[r[f'R_minus_S_nu{j}']for j in (3,2,1)]]
    result=[]
    for n in [6,5,4]:
        for a in itertools.combinations(axis,n):
            c=rule(a)
            if sum(abs(u)for u in c.values())>1.12:continue
            e=sum(w*np.asarray(table[z])for z,w in terms(c).items())
            result.append(dict(angles=a,estimates=e.tolist(),deviation=(e-ref).tolist()))
    a=sum(w*np.asarray(table[z])for z,w in terms(enriched()).items())
    return dict(columns=['H3','D0','shift','R_minus_S_nu3','R_minus_S_nu2','R_minus_S_nu1'],
                points=table,reference=ref,rules=result,
                enriched=dict(estimates=a.tolist(),deviation=(a-ref).tolist()))
if __name__=='__main__':
    data=generate()
    print(data['rules'][0])
    (out/'v20cmna_controls.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')

