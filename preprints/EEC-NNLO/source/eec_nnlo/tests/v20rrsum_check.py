"""End-to-end ledger tests independent of the per-id addition loop."""
import argparse
from collections import Counter
from decimal import Decimal as D,localcontext
from importlib import import_module
from v20rrsum import colors,physical,points,powers,get,gap,save,digest,Ledger,with_weights,total
from v20rrsum_at import evaluate,ADAPTERS

def test_coverage(out,cov):
    rows=get('v20ledger_partition')['rows']
    assert len(cov['baseline_ids'])==86 and len(cov['all_quartet_M0_M1_only_or_better'])==58
    ok={}
    for key,B in cov['blocks'].items():
        done=set(B['covered']['ids']);miss=set(B['uncovered']['ids'])
        assert done.isdisjoint(miss)and done|miss==set(range(630))
        assert all(i in done for i in cov['baseline_ids'])
        assert B['uncovered']['topologies']['connected']==497
        assert set(B['quartet_M0_M1_without_finite'])==set(cov['all_quartet_M0_M1_only_or_better'])&miss
        for tag in ('covered','uncovered'):
            s=B[tag]
            assert s['records']==sum(rows[i]['records']for i in s['ids'])
            for c in colors:
                n=sum(rows[i]['records_by_color'].get(c,0) for i in s['ids'])
                assert n==s['records_by_color'][c]
                assert set(s['ids_by_color'][c])=={i for i in s['ids']if c in rows[i]['records_by_color']}
        for z in B['points']:
            assert out['sources'][z]['coverage']==key
            assert set(map(int,out['sources'][z]['additional']))|set(cov['baseline_ids'])==done
            assert out['values'][z]['Fff']==out['values'][z]['S']==['0']*5
        ok[key]=[len(done),B['covered']['records']]
    assert sorted(z for b in cov['blocks'].values()for z in b['points'])==sorted(points)
    for fn,h in cov['sha256'].items():assert digest(fn)==h,('stale input',fn)
    return ok

def test_midpoint(out):
    # Use only independently archived block totals, not the per-id data.
    summands=[get('v20ledger_answer')['values']['0.5']]
    tags=['master_anti','master_one','master_68','rb7_total','rb9_total','rb14_total']
    if 'v20pure281'in out['sources']['0.5']['additional'].values()and '281'not in get('v20rb9_total')['rows']:
        tags.append('pure281')
    for tag in tags:
        obj=get('v20'+tag)
        v=obj['total']if 'total'in obj else obj['values']['0.5']
        summands.append({k:seq[2:]for k,seq in v.items()})
    err=gap(with_weights(total(summands)),out['values']['0.5'])
    assert err<D('1e-19')
    return str(err)

def test_rejection():
    led=Ledger();led.primary()
    i=189
    data=led.tables['0.5'][i]['data']
    try:led.insert('0.5',i,data,'repeat',0)
    except ValueError:pass
    else:raise AssertionError('primary duplicate accepted')
    try:led.insert('0.5',i,dict(list(data.items())[:1]),'incomplete',0)
    except AssertionError:pass
    else:raise AssertionError('incomplete colours accepted')
    try:led.insert('0.5',i,{c:v[:-1]for c,v in data.items()},'no-finite',0)
    except AssertionError:pass
    else:raise AssertionError('missing finite order accepted')
    return ['primary_duplicate','missing_color','missing_finite']

def test_interfaces(out,cov):
    seen=set()
    for name in cov['primary_source_by_extra_id'].values():
        tag=name.removeprefix('v20')
        if tag not in ADAPTERS:continue
        lib,compiler,transfer,_=ADAPTERS[tag]
        m=import_module('v20'+lib)
        assert callable(getattr(m,compiler))
        if transfer:assert callable(getattr(m,transfer))
        seen.add(tag)
    a=evaluate(['.01','0.100','0.50','.99','C_parameter'])
    assert a['ids']==out['common_ids']
    for k,t in a['values'].items():assert t==out['common_values'][k]
    b=evaluate(['.5'],subset='midpoint')
    assert b['values']['0.5']==out['values']['0.5']
    return sorted(seen)

def test_two_seven():
    first=get('v20rrsum_first7')
    second=get('v20rrsum_eval_rb7')
    assert first['settings']!=second['settings']
    accepted=[];failed=[]
    for i,v in first['by_id'].items():
        for z,row in v.items():
            shifted=D(first['circle_shifts'][i][z])
            if shifted>=D('1e-10'):
                failed.append((i,z,shifted))
                continue
            accepted.append(gap(row,second['by_id'][i][z]))
    assert set(z for i,z,s in failed)=={'0.01','0.99'}
    assert max(accepted)<D('1e-10')
    return dict(common_validated=len(accepted),max_shift=str(max(accepted)),excluded_first=len(failed))

def cross():
    from v20rrsum_eval import evaluate as euler
    d=euler('master_anti',['0.01','0.37','0.5','0.99','C_parameter'])
    assert max(D(v)for tbl in d['archive_shifts'].values()for v in tbl.values())<D('1e-10')
    assert max(D(v)for tbl in d['circle_shifts'].values()for v in tbl.values())<D('1e-10')
    r0=get('v20ledger_recheck')['values']['0.37']
    r1={k:L[2:]for k,L in d['by_id']['189']['0.37'].items()}
    d['off_grid_0.37_86_plus_189']=with_weights(total([r0,r1]))
    save('_offgrid',d)
    return d['archive_shifts']

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--off-grid',action='store_true')
    args=parser.parse_args()
    with localcontext()as dc:
        dc.prec=65
        out=get('v20rrsum');cov=get('v20rrsum_coverage')
        passed=dict(checked_blocks=test_coverage(out,cov),independent_block_sum_shift=test_midpoint(out),
                    rejected=test_rejection(),interface_imports=test_interfaces(out,cov))
        passed['missing_adapters']=sorted({v.removeprefix('v20')for v in cov['primary_source_by_extra_id'].values()}-set(passed['interface_imports']))
        passed['two_squared_7_transports']=test_two_seven()
        if args.off_grid:print('189 rerun',cross(),flush=True)
        print(passed,flush=True)
        save('_check',passed)

