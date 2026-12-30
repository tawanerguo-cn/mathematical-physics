from v11angroll import *
from flint import fmpq_mpoly_ctx
def check():
    tab=[json.loads((root/('results/'+k+'.json')).read_text()) for k in ('v8double','v11angwall')]
    C=fmpq_mpoly_ctx.get(('x','y','H','A','B','e'))
    x,y,H,A,B,e=C.gens()
    def q(t):return 2-(3+e)*t
    X=x*(1-x);Y=y*(1-y)
    r=(A+B+H)*(A*A*Y*Y*q(X)+B*B*X*X*q(Y))
    d=3*A*B*H*X*Y
    for k in cols:
        (N,D),(P,L)=[[C.constant(0)+C.from_dict({t:q for t,q in parse(row[k][j],C).terms()}) for j in ('numerator','denominator')] for row in tab]
        f={'FFA':2*e*(e-1)*(2*e-1),'FFf':4*e*(2*e-1)}.get(k,0)
        assert (P*D-N*L)*d==f*r*D*L
    tab=json.loads((root/'results/v11ang.json').read_text())
    v=np.array(tab['direct'][1])
    assert np.max(abs(v-tab['folded'][-1]['val'])/(1+abs(v)))<1e-9
    t=np.arange(128)*pi/64
    vals,k,r=fold(np.array([[1-.99*np.cos(t),np.cos(t),np.ones_like(t)]]))
    assert abs(vals[0,1]-1/sqrt(1-.99**2))<1e-10
    ref=json.loads((root/'results/v11angcheck.json').read_text())
    target=np.array(ref['target'])
    for n,row in ref['trials']:
        if abs(n)==7:assert max(abs(target-row))<.014
    print('angular kernel: roll, partitions, wall spin correction, AP limits pass')
def parse(s,C):
    import re
    assert re.fullmatch('[0-9 xyHABe*+/^-]+',s)
    return C.constant(0)+eval(re.sub(r'(\d+)/(\d+)',r'Q(\1,\2)',s).replace('^','**'),{'__builtins__':{},'Q':Q},dict(zip(C.names(),C.gens())))
if __name__=='__main__':check()
