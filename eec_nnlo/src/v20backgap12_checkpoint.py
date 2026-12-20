"""Archive the proved sum, its complement, and independent high-pole diagnostics."""
from v20backgap12_join import *
def dump_term(c,t,w):
    return [int(c),list(map(int,t)),list(map(str,w.coeffs()))]
def prepare(k):
    a=Group(k).solve()
    newrows=regroup(new(k))
    T={n:(fs,rows)for n,fs,rows in inputs(k)}
    Q=get(f'v20backgap12_mix_{k}_3_18_26')
    q2=get(f'v20backgap12_fast_{k}_2_22_30')
    missing=[];todo={}
    for g,fn in a.missing:
        if g=='primary4':
            name=fn[1].split(f'_{k}_',1)[1]
        else:
            assert g=='second'
            name='m_'+fn[-1].split(f'_{k}_',1)[1]
            fs,old=T[name]
            assert sorted(map(lambda r:dump_term(*r),old))==sorted(map(lambda r:dump_term(*r),newrows[fs]))
        fs,rows=T[name]
        missing.append(name)
        todo[name]={'group':g,'fs':list(fs),'rows':[dump_term(*r)for r in rows]}
    def series(name):
        z=np.array(Q[name]['values'])[:,:,-2:]
        assert z.shape==(2,7,2)
        return z
    def summary(names):
        return sum((series(x) for x in names),start=np.zeros((2,7,2)))
    test={}
    for g in ('primary4','second'):
        names=[n for n in Q if (n.removeprefix('m_').count('_')==3)==(g=='second') and n not in missing]
        v=summary(names)
        h=mats(a.subtotal(g))[:,:2]
        # q2 is optional and covers a subset of the old k=2 families.
        test[g]={'old_family_count':len(names),'abs_residual':abs(v[1]-h).tolist(),
                 'max_abs_residual_by_order':abs(v[1]-h).max(0).tolist(),

                 'grid_difference_sum':sum(abs(series(n)[1]-series(n)[0])for n in names).tolist()}
        if all(n in q2 for n in names):
            R=sum(np.array(q2[n]['values'])[:,:,-3:]for n in names)
            test[g]['q2_residual']=abs(R[1]-mats(a.subtotal(g))[:,:3]).max(0).tolist()
            test[g]['q2_grid_change']=abs(R[1]-R[0]).max(0).tolist()
    estimates=mats(a.subtotal())[:,:2]+summary(missing)
    target=np.array([-3,-.75,3.75,0,0,0,0]if k==2 else [0,0,1.5,0,0,0,0])
    test['leading_target']=target.tolist()
    test['leading_max_difference']=float(abs(estimates[1,:,0]-target).max())
    print(k,missing,'leading',test['leading_max_difference'],'closure',test['primary4']['max_abs_residual_by_order'],test['second']['max_abs_residual_by_order'],flush=True)
    return {'missing':missing,'exact_subtotal':pretty(a.subtotal()),
            'diagnostic_mixed_high_poles':estimates.tolist(),'checks':test,
            'sources':a.files,'parts':{g:pretty(a.subtotal(g))for g in ('central2and3','mirror','primary4','second')},
            'complement':todo}
if __name__=='__main__':
    install(829)
    dst={'status':'partial; add all complement integrals exactly once',
         'normalization':'FP_eta, spectator and detector average, exp(-2 EulerGamma b), no outside Gamma or Jacobian',
         'colors':colors,'high_pole_axes':['Chebyshev level 18,26','color','b^-4,b^-3'],
         'blocks':{k:prepare(k)for k in (3,2)}}
    (results/'v20backgap12_partial.json').write_text(json.dumps(dst,indent=1)+'\n',encoding='utf8')
