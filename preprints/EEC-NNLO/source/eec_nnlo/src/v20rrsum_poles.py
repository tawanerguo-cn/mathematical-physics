"""Pole diagnostics for the additive unpinched RR ledger. Finite orders are never inferred."""
from v20rrsum import (colors,physical,results,scope,points,powers,Ledger,fmt,gap,with_weights,
                      D,localcontext,get,save,digest)
from v20ledger_poles import exact,orders,moment,check,mp,s
import gzip,json
from functools import lru_cache
from collections import Counter

def direct(cov):
    """Project 47 quartets by id, and 497 remaining connected geometries as one block."""
    rows=get('v20ledger_partition')['rows']
    base=set(cov['baseline_ids'])
    extra=set(cov['all_quartet_M0_M1_only_or_better'])-base
    conn=set(range(len(rows)))-base-extra
    assert len(extra)==47 and len(conn)==497 and all(rows[i]['topology']=='connected'for i in conn)
    banks=[]
    for name in ('v17beta','v17qbeta'):
        with gzip.open(results/(name+'.json.gz'),'rt',encoding='utf8')as f:banks.append(json.load(f))
    def compute(ids):return exact({tuple(rows[i]['masks'])for i in ids},*banks)
    valid={tuple(r['masks'])for r in rows}
    nonempty={tuple(e)for bank in banks for e,_,v in bank if v}
    assert nonempty<=valid
    # Fixed input geometry. Reuse the direct id computation on later additions
    # to the finite-part ledger, with exact subset checks below on each refresh.
    stamp={p:digest(p)for p in ('v16all.json','v17beta.json.gz','v17qbeta.json.gz')}
    path=results/'v20rrsum_idpoles.json'
    old=get('v20rrsum_idpoles')if path.exists()else {}
    if old.get('sha256')==stamp:
        singles={int(i):{c:s.sympify(v)for c,v in row.items()}for i,row in old['ids'].items()}
        assert set(singles)==set(range(len(rows)))
    else:
        singles={}
        for i,row in enumerate(rows):
            singles[i]=compute([i])if tuple(row['masks']) in nonempty else {c:0 for c in orders}
            if (i+1)%100==0:print('id projections',i+1,flush=True)
        save('_idpoles',dict(sha256=stamp,powers_direct=orders,
            ids={i:{c:str(v)for c,v in q.items()}for i,q in singles.items()}))
    for i,row in singles.items():
        assert all(c in rows[i]['records_by_color']or not v for c,v in row.items())
    z,M=check.z,check.M
    X=M*(z-3)*(z-1)/(8*z**5)-(5*z-6)/(16*z**4)
    Y=M*(z**2-6*z+6)/(4*z**5)-3*(z-2)/(4*z**4)
    Z=M*(3*z**2-14*z+12)/(4*z**5)-(2*z-3)/z**4
    expected={'FAA':{439:4*X,448:X,504:X},
              'FAf':{30:4*X/9,170:-4*X/9,193:Z,234:4*X/9,257:Y,439:Y,590:4*X/3}}
    assert all(not s.cancel(singles[i][c]-expected.get(c,{}).get(i,0))
               for i in extra for c in orders)
    assert {i for group in expected.values()for i in group}<=set(
        cov['blocks'][next(k for k,b in cov['blocks'].items()if '0.5'in b['points'])]['covered']['ids'])
    connected=compute(conn)
    base_data=get('v20ledger_exact')['angular']
    def simplify(a):return check.simp(s.cancel(s.together(a)))
    def plus(k):
        return {c:simplify(sum(v*n for v,n in Counter(singles[i][c]for i in k).items()))for c in orders}
    for subset,expected in ((conn,connected),(base,base_data['covered'])):
        rowsum=plus(subset)
        assert all(not s.cancel(rowsum[c]-s.sympify(expected[c]))for c in orders)
    def encode(rank):
        return dict(angular={c:str(v)for c,v in rank.items()},C_parameter={c:str(moment(v)) for c,v in rank.items()})
    groups={'connected497':encode(connected)}
    for k,d in cov['blocks'].items():
        ids=set(d['covered']['ids'])-base
        rem=extra-ids
        known,unknown=plus(ids),plus(rem)
        for c in orders:
            known[c]=simplify(known[c]+s.sympify(base_data['covered'][c]))
            unknown[c]=simplify(unknown[c]+connected[c])
            assert not s.cancel(known[c]+unknown[c]-s.sympify(base_data['all'][c]))
        groups[k]=dict(covered=encode(known),uncovered=encode(unknown))
    return groups,singles

@lru_cache(None)
def value(v,z):
    if not v:return D(0)
    y=s.N(moment(v),60)if z=='C_parameter'else check.at(check.evaluator(v),z)
    return D(str(y))

def compare(out,cov,ledger,groups,singles):
    worst={k:D(0)for k in ('per_id','covered','uncovered')}
    counters={k:0 for k in worst}
    closed_minus_open={}
    for z,r in out['values'].items():
        for i,u in ledger.tables[z].items():
            for c,n in orders.items():
                if c not in u['data']:continue
                x=value(singles[i][c],z)
                d=abs(x-D(u['data'][c][n+6]))/(1+abs(x))
                if z=='C_parameter':
                    # z(1-z) need not remove distributional terms on a single
                    # unpinched numerator. Keep them out of the open-angle test.
                    if d>=D('1e-10'):
                        closed_minus_open.setdefault(i,{})[c]=fmt(D(u['data'][c][n+6])-x)
                    continue
                worst['per_id']=max(worst['per_id'],d)
                counters['per_id']+=1
                assert d<D('1e-10'),(i,z,c,x,u['data'][c][n+6],d)
        key=out['sources'][z]['coverage']
        for c,n in orders.items():
            x=value(s.sympify(groups[key]['covered']['angular'][c]),z)
            if z=='C_parameter'and abs(D(r[c][n+4])-x)>D('1e-10')*(1+abs(x)):
                # For future asymmetrical subsets, keep a non-cancelling
                # endpoint term visible without treating it as a failed
                # open-angle check or silently fitting it into that check.
                groups[key].setdefault('C_dimensional_minus_open',{})[c]=fmt(D(r[c][n+4])-x)
                continue
            worst['covered']=max(worst['covered'],abs(x-D(r[c][n+4]))/(1+abs(x)))
            counters['covered']+=1
    return worst,counters,closed_minus_open

def subtract(out,groups,worst,counters):
    poles=get('v20hardpole')
    assert poles['powers']==powers[:4]and poles['colors']==list(colors)
    target=get('v20ledger_constraints')['all_rr']
    allpoints={}
    check_max={'vs_RR_factorization':D(0),'vs_v17check':D(0)}
    for z,row in out['values'].items():
        if z=='C_parameter':
            orders_here=powers[:3]
            source='v20ledger_constraints.all_rr.C_parameter'
            full={c:list(map(D,target[z][c]))for c in colors}
        else:
            orders_here=powers[:4]
            source='-(VV+UV+RV) in v20hardpole'
            cuts=poles['points'][format(D(z),'.2f')]['cuts']
            full={c:[-sum(D(cuts[k][j][l])for k in ('VV','UV','RV'))for l in range(4)]
                  for j,c in enumerate(colors)}
            check_max['vs_RR_factorization']=max(check_max['vs_RR_factorization'],gap(full,dict(zip(colors,cuts['RR']))))
            check_max['vs_v17check']=max(check_max['vs_v17check'],gap({c:v[:3]for c,v in full.items()},{c:target[z][c]for c in colors}))
        remaining={c:[x-D(row[c][j])for j,x in enumerate(full[c])]for c in colors}
        key=out['sources'][z]['coverage']
        for c,n in orders.items():
            if z=='C_parameter'and c in groups[key].get('C_dimensional_minus_open',{}):continue
            x=value(s.sympify(groups[key]['uncovered']['angular'][c]),z)
            worst['uncovered']=max(worst['uncovered'],abs(x-remaining[c][n+4])/(1+abs(x)))
            counters['uncovered']+=1
        allpoints[z]=dict(coverage=key,powers=orders_here,source=source,
            full_reference=with_weights(full),uncovered_required=with_weights(remaining))
    return allpoints,{k:fmt(v)for k,v in check_max.items()}

def main():
    mp.dps=80
    with localcontext()as dc:
        dc.prec=62
        out=get('v20rrsum');cov=get('v20rrsum_coverage')
        ledger=Ledger();ledger.primary();ledger.extra()
        assert json.loads(json.dumps(ledger.summarize()[0]))==out,'Refresh v20rrsum before projecting.'
        groups,singles=direct(cov)
        worst,counters,closed_minus_open=compare(out,cov,ledger,groups,singles)
        vals,checks=subtract(out,groups,worst,counters)
        print('scaled maxima',worst,counters,checks,flush=True)
        assert max(worst.values())<D('1e-10')
        assert D(checks['vs_RR_factorization'])<D('1e-24')
        obj=dict(scope=scope,note='Pole checks only. Lower pole differences are targets for the omitted raw ids. No finite reconstruction. The full cut projections share integrated counterterms.',
            direct='v17beta and v17qbeta projected before adding Laurent data. The base block uses v20ledger_exact. M=log(1-z).',
            powers_direct=orders,groups=groups,
            extra_quartets={i:{c:str(x)for c,x in q.items()}for i,q in singles.items()
               if i in ledger.quartets-ledger.old},
            all_raw_ids={i:{c:str(x)for c,x in q.items()}for i,q in singles.items()},
            nonzero_ids={c:[i for i,row in singles.items()if row[c]]for c in orders},
            by_id_note='Every row is in b=-epsilon. Only powers_direct are computed here. Zero rows never imply finite coverage.',
            C_note='C_parameter under groups is the moment of an open pole. Individual dimensional moments can differ. See also v20rrsum_moments.json. per_id comparisons refer to the open interval only.',
            C_dimensional_minus_open_nonzero=closed_minus_open,
            scaled_maxima={k:fmt(v)for k,v in worst.items()},comparisons=counters,full_checks=checks,
            sha256={p:digest(p)for p in ('v20rrsum.json','v20rrsum_coverage.json','v20hardpole.json',
                'v20rrsum_idpoles.json','v20ledger_constraints.json','v20ledger_exact.json','v17beta.json.gz','v17qbeta.json.gz')},points=vals)
        save('_poles',obj)
if __name__=='__main__':main()

