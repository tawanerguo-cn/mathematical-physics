"""Born-normalized C_F C_A T_F n_f forward contact at mu=Q."""
from functools import lru_cache
from v20jetjoin import read,results,matching,json,s,powers,Join,vec,addv
from v20endface_contact import endpoints as projected
from endpoints import _read,CF,CA,F
SAVE=results/'v20endface_FAf.json'
def assemble(rebuild=False):
    ledger=read('jetjoin_FAf')
    if rebuild:
        A=Join(4);A.certain()
        assert json.loads(json.dumps(A.record()))==ledger
    assert ledger['rg_ok'] and ledger['count']==ledger['records']==15844
    assert not (ledger['rows_left'] or ledger['uncovered'])
    units=[str(k) for part in ledger['parts'].values() for k in part['units']]
    assert len(set(units))==len(units)
    rr=addv(vec(part['b'],powers)for part in ledger['parts'].values())
    assert rr==vec(ledger['b'],powers)
    rv=vec(read('rvjet_exact_FAf')['K3q3_epsilon'],epsilon=True)
    full=addv([rr,rv])
    def eps(v):
        return {str(j):str(s.expand(t*(-1 if j%2 else 1)))for j,t in zip(powers,v)}
    ref=read('end_match')['K3_three_four_required']['q']
    total=eps(full)
    residual={}
    for j in range(-5,1):
        target=_read(ref.get(str(j),'0')).coeff(CF,1).coeff(CA,1).coeff(F,1)
        gap=s.expand(_read(total[str(j)])-target)
        assert gap==0,(j,gap)
        residual[str(j)]=str(gap)
    X=-full[-1]
    m=matching('FAf',full_cut=X)
    assert s.expand(X-s.sympify(ledger['X']))==0
    assert s.expand(m['V0']+X/48-_read(read('endface_contact')['colors']['FAf']['V0_before_X']))==0
    for k in ('J3q','W','V0'):
        assert not m[k].free_symbols and s.expand(m[k]-s.sympify(ledger[k]))==0
    return dict(scheme='Born, mu=Q. Color stripped. J and K in (alpha_s/(4pi))^3. V0 in (alpha_s/(2pi))^3.',
      color='CF CA TF nf',tree_records=ledger['count'],tree_units=len(units),
      K3q4_epsilon=eps(rr),K3q3_epsilon=eps(rv),K3q34_epsilon=total,
      tree_face_additions_b=dict(mixed=read('jaf_matched')['correction'],
                                  without_full_mass=ledger['parts']['jthirteen_contact']['b']),
      RG_difference_epsilon=residual,X=str(X),**{k:str(v)for k,v in m.items()},
      decimal={k:str(s.N(v,45))for k,v in m.items()})
@lru_cache(None)
def closed():
    q=read('endface_FAf')
    return {k:_read(q[k])for k in ('X','J3q','V0','W')}
def endpoints(**kwargs):
    return projected('FAf',full_cut=closed()['X'],**kwargs)
if __name__=='__main__':
    o=assemble(True)
    SAVE.write_text(json.dumps(o,indent=2)+'\n',encoding='utf8')
    print(closed(),flush=True)
