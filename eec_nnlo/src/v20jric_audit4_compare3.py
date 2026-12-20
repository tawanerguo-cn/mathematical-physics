"""Assemble independent local integrations against the five analytic RV groups."""
from v20jric_audit4_other3 import fetch,results,s,fsum,json
def run():
    data={}
    for c in ('FFF','FFA','FAA'):
        done=fetch('v20jric_audit4_other_'+c)
        pent=fetch('v20rvjet_angular_audit_'+c)
        fp=fetch('v20jric_audit4_fp')[c]['by_N']
        assert set(fp)==set(done['by_N'])|{'013715'}
        assert pent['fp']==fp['013715'][3]
        values=[fsum([p['three'][i]for p in done['by_N'].values()]+
           [pent['derivative']['three'][i],pent['frozen']['three'][i],float(s.Rational(pent['fp']))])for i in (0,1)]
        errors=[[abs(t)for t in p['diff']]for p in done['comparisons'].values()]+[list(map(abs,pent['difference']['three']))]
        maxerr=list(map(max,zip(*errors)))
        exact=sum(s.sympify(p['K3_exact'])for p in done['comparisons'].values())+s.sympify(pent['analytic']['-3'])
        assert max(maxerr)<1e-10 and max(abs(r-float(exact))for r in values)<1e-10
        print(c,values,exact,maxerr)
        data[c]=dict(by_N_count=len(fp),Gauss_nodes=[15,23],K3_direct=values,K3_analytic=str(exact),max_abs_difference_per_group=maxerr)
    (results/'v20jric_audit4_compare3.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
