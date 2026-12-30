"""Read-back, word-level numerical validation, change of variables and G."""
import json
from functools import lru_cache
from mpmath import mp
from moments_euler import shuffle
from v20jetone_exact import word_numeric
from v20edgeGH_check import results,s,valueG,valueH,identities
def read(stem):return json.loads((results/(stem+'.json')).read_text(encoding='utf8'))
def verify_H(N=290):
    H=read('v20edgeH')
    assert not s.expand(s.sympify(H['value'])-valueH())
    assert H['words']==57 and H.get('identical_words')
    with mp.workdps(90):
        @lru_cache(None)
        def evaluate(w):
            if not w:return mp.one
            if w==(0,)or w==(1,):return mp.zero
            if w[0]==1:M=shuffle((1,),w[1:])
            elif w[-1]==0:M=shuffle(w[:-1],(0,))
            else:return word_numeric(w,N=N)
            return -mp.fsum(q*evaluate(v)for v,q in M.items()if v!=w)/M[w]
        basis=[mp.mpf(str(s.N(s.sympify(q),90)))for q in H['basis']]
        vals=[]
        for c,k,w in H['terms']:
            letter=tuple((0,1,-1)[i]for i in w)
            vals.append(mp.mpf(str(s.N(s.Rational(c),90)))*basis[k]*evaluate(letter))
        q=mp.fsum(vals)
        delta=abs(q-mp.mpf(str(s.N(valueH(),90))))
        assert delta<mp.mpf('1e-72'),delta
        return dict(terms=N,decimal=mp.nstr(q,77),deviation=mp.nstr(delta,8))
def check():
    info=read('v20edgeGH_check')
    assert identities()==info['symbolic_map']
    G=read('v20edgeG')
    assert not s.expand(s.sympify(G['value'])-valueG())
    assert not s.expand(sum(s.sympify(v['value'])for m,v in G['pieces'].items()if m!='unit')-valueG())
    assert all(t['exact']for t in info['G_orders'].values())
    assert max(info['direct_quadrature'][-1]['abs_difference'])<1e-8
    return verify_H()
def test_edgeGH():check()
if __name__=='__main__':
    r=check()
    (results/'v20edgeH_words.json').write_text(json.dumps(r,indent=1)+'\n',encoding='utf8')
    print('PASS',r)
